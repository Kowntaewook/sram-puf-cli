"""Matched XMC replay with exact stop counts for all eleven windows."""

import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory

import numpy as np

import residual48_study as prev
import strata48_method as rule
from residual48_study import (
    EXTRA,
    HOLDOUT,
    OMITS,
    PANELS,
    PREFIX,
    assignments,
    base,
    boot,
    budget,
    decisions,
    draw,
    follow,
    lower,
    merge,
    old,
    rare,
)

SEEDS = dict(fresh=20301111, confirm=20301121)
TAIL = dict(fresh=20301131, confirm=20301141)
ALL = ('protected', *rule.METHODS)
WINDOWS = (*old.WINDOWS, *EXTRA, HOLDOUT)


def write(name, rows):
    prev.write(name, rows, folder=rule.OUT)


class Strata:
    seeds = SEEDS
    tail = TAIL
    methods = ALL
    folder = rule.OUT

    @staticmethod
    def adjustments(x, radius):
        prior = follow.scale(rule.prior.correction(x.T, radius), radius)
        return 0.0, prior, rule.correction(x.T, radius)


def values(anchor, before, after, half, training, methods=ALL, scales=None):
    for m, e in zip(methods, (anchor, before, after), strict=True):
        fields = [e, e * e]
        if not training:
            # Scale only the reported interval. The original radius still governs model selection.
            h = half if scales is None or m not in scales else half * scales[m]
            valid = np.isfinite(e) & np.isfinite(h) & (h > 0)
            # Each reference records paired second moments against the new estimate.
            delta = e - after
            fields.extend(
                [2 * h, valid & (abs(e) <= h), ~valid, delta * delta, (delta * (e + after)) ** 2]
            )
        yield m, fields


def records(panel, window, f, boards, v, med, x, stops, conditional, study=Strata):
    t = next(iter(stops))
    (opposite,) = [p for p in PANELS if p != panel]
    first = window == HOLDOUT
    if first:
        n = PREFIX[t]
        enabled = rule.prior.baseline.abstain(
            rule.prior.baseline.moderate(np.sqrt(v[boards[:, :n]])).sum(1), n
        )
        fallback = x @ np.asarray(rule.guard.fallback())
    shared = []
    if conditional:
        shared.append(([0.5], 48, None))
    else:
        shared.append((list(stops), 'all', None))
        for target, ns in stops.items():
            for k, mask in old.study.old.strata(ns):
                if k == 'all' or (target, k) == (0.5, 48) or (k == 'early' and window not in old.WINDOWS):
                    continue
                shared.append(([target], k, np.flatnonzero(mask)))
    radius = rule.prior.baseline.rank.radius(x.T, PREFIX[t])
    original, prior, change = study.adjustments(x, radius)
    for source in [opposite] if first else [opposite, panel]:
        training = source == panel
        omits = ['none'] if first else [o for o in OMITS if not training or o != window]
        for o, blend, reg, picks, half in decisions(x, t, source, omits, False):
            shift = np.where(picks[1], blend, reg)
            anchor = np.where(enabled, fallback, shift + original) if first else shift + original
            before = np.where(enabled, fallback, shift + prior) if first else shift + prior
            after = np.where(enabled, fallback, shift + change) if first else shift + change
            err = med - f.mean()
            for m, fields in values(
                err + anchor, err + before, err + after, half, training, study.methods,
                getattr(study, 'width_scales', None),
            ):
                for targets, k, mask in shared:
                    if training and ((window in EXTRA) != (k == 'all') or k == 'early'):
                        continue
                    if mask is None:
                        row = (len(med), *(v.sum() for v in fields))
                    else:
                        row = (len(mask), *(v[mask].sum() for v in fields))
                    for target in targets:
                        yield (panel + '_' + window, target, k, m, o, source), row


def scores(panel, w, f, boards, x, v, stops, conditional=False, study=Strata):
    # The shared center uses the target and actual stop. Only ordinary profiles can share.
    subsets = (
        [{t: ns} for t, ns in stops.items()]
        if w == HOLDOUT
        else [
            {t: ns for t, ns in stops.items() if PREFIX[t] == n} for n in sorted({PREFIX[t] for t in stops})
        ]
    )
    for subset in subsets:
        t = next(iter(subset))
        med, features = base.profiles(panel, w, f, boards, x, v, t, subset[t])
        yield from records(panel, w, f, boards, v, med, features, subset, conditional, study)


def batch(job, study=Strata):
    panel, sample, j = job
    seed = study.seeds[sample] * 100 + j
    boards, cols = draw(panel, seed, 100000)
    rows, costs = [], []
    for window in old.WINDOWS if j < 6 else (*EXTRA, HOLDOUT):
        f, x, v, stops = assignments(panel, window, boards, cols)
        rows.extend(scores(panel, window, f, boards, x, v, stops, study=study))
        if j < 6:
            for t, ns in stops.items():
                bills = list(base.invoices(panel, window, seed, sample + '-' + str(j), t, ns, cols))
                costs.extend(r for r in bills if r['method'] in ('fixed46', 'balanced'))
                ref = next(r for r in bills if r['method'] == 'switch')
                costs.extend(dict(ref, method=m) for m in study.methods)
    return rows, costs


def groups():
    # Reuse the exact three-window C++ filter. The last padding column is discarded.
    for j in range(0, len(WINDOWS), 3):
        yield j, WINDOWS[j : j + 3]


def payload(panel, windows):
    meta = boot.metadata(panel)
    with np.load(boot.DATA / (panel.lower() + '.npz')) as data:
        names = data['windows'].tolist()
        padded = [*windows] + [windows[-1]] * (3 - len(windows))
        counts = data['counts'][:, [names.index(w) for w in padded]]
    grid = counts[:, :, boot.TRIPLE_PAIRS].sum(3).transpose(0, 2, 1)
    return ' '.join(map(str, [meta['boards'], meta['bits'], *np.ravel(boot.BLOCK), *grid.ravel()])).encode()


def tail(exe, panel, sample, index, windows, study=Strata):
    seed = study.tail[sample] * 100 + index + old.PANELS.index(panel)
    count = rare.COUNT if not index else 15000
    result = subprocess.run(
        [exe, str(seed), str(count + 32)], input=payload(panel, windows), stdout=subprocess.PIPE, check=True
    )
    records = np.frombuffer(result.stdout, dtype=rare.RECORD)
    lookup = np.full(512, -1, dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    rows, totals = [], []
    for j, w in enumerate(windows):
        part = records[records['window'] == j]
        boards, perms = part['ids'], part['perm']
        if (
            len(part) != count + 32
            or np.any(np.diff(np.sort(boards, axis=1), axis=1) == 0)
            or np.any(np.sort(perms, axis=1) != np.arange(9))
        ):
            raise ValueError('Invalid conditional allocation.')
        mask = budget.BITS[perms[:, boot.BLOCK]].sum(2)
        f, x, v, stops = assignments(panel, w, boards, np.tile(lookup[mask], (1, 4)))
        ids = np.flatnonzero(stops[0.5] == 48)[:count]
        if len(ids) != count:
            raise ValueError('Insufficient conditional draws.')
        rows.extend(scores(panel, w, f, boards[ids], x[ids], v, {0.5: stops[0.5][ids]}, True, study))
        totals.append(
            dict(
                panel=panel + '_' + w,
                sample=sample,
                proposed=int(part['attempt'][ids[-1]]),
                retained=len(ids),
            )
        )
    return rows, totals


def supplemental(r):
    return r['panel'][8:] not in old.WINDOWS and r['stop'] != 'all'


def run(workers, study=Strata):
    from functools import partial

    save = partial(prev.write, folder=study.folder)
    prev.verify()
    streams = {s: [] for s in study.seeds}
    costs, totals = [], []
    with TemporaryDirectory() as tmp, ProcessPoolExecutor(max_workers=workers) as pool:
        exe = rare.build(tmp)
        tails = [
            (s, pool.submit(tail, exe, p, s, i, w, study))
            for i, w in groups()
            for p in PANELS
            for s in study.seeds
        ]
        jobs = [(p, s, j) for j in range(12) for p in PANELS for s in study.seeds]
        for (_, s, _), (rows, bills) in zip(jobs, pool.map(partial(batch, study=study), jobs), strict=True):
            streams[s].extend(rows)
            costs.extend(bills)
        for s, future in tails:
            rows, proposals = future.result()
            streams[s].extend(rows)
            totals.extend(proposals)
    data = [r for s in streams for r in merge(streams[s], s)]
    data.extend(merge(streams['fresh'] + streams['confirm'], 'pooled'))
    save('training', [r for r in data if 'hits' not in r])
    data = [r for r in data if 'hits' in r]
    table = dict(complete=[], deletion=[], holdout=[], supplement=[])
    for r in data:
        f = (
            'supplement'
            if supplemental(r)
            else (
                'holdout'
                if r['panel'][8:] == HOLDOUT
                else 'complete' if r['omitted'] == 'none' else 'deletion'
            )
        )
        table[f].append(r)
    for name, size in zip(table, (176, 1760, 8, 12 * 2 * (7 * 11 + 1)), strict=True):
        if len(table[name]) != 9 * size:
            raise ValueError('Incomplete XMC replay for ' + name)
        for r in table[name]:
            r['simultaneous_low_pct'] = lower(r['hits'], r['trials'], size)
        save(name, table[name])
    save('cost', costs)
    save('proposals', totals)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    run(parser.parse_args().workers)
