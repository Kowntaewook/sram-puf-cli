"""Replay external intervals with ordinary and independently conditioned assignments."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import permutations
from pathlib import Path

import numpy as np

import residual48_external as prev
from strata48_external import adjustment, adaptive, compact, permutation_change
from strata48_rare import conditional
from strata48_study import PREFIX, lower, write

SEEDS = dict(fresh=20301211, confirm=20301221)
# Exploratory inventory follow-up after seeing the first stop-balanced width increase.
# Keep the same 24 cells, counts and criteria on fresh assignments. Compare both
# mean widths against the fixed reserved mean and keep both initial tables intact.
FOLLOW = dict(fresh=20301311, confirm=20301321)
# A constant early shrink factor missed 95% at a rare 36-chip stop.
# Freeze the continuous adaptive alternative for the same tests on new draws.
MODES = {
    'base': (SEEDS, ''),
    'compact': (FOLLOW, 'tight_'),
    'adaptive': (dict(fresh=20301411, confirm=20301421), 'adaptive_'),
}
RARE = ((0.2, 36), (0.2, 24), (0.3, 36), (0.3, 24), (0.4, 24))
LABELS = ('AuthentiMem_02_10', 'AuthentiMem_11_19')
COUNT = 6000
METHODS = ('external_mean', 'blocks', 'inventory', 'blocks_stop', 'inventory_stop')


def inventory_center(y, idx, S):
    a = 0.5
    m, n = y.shape
    g = len(S)
    gid = (g * np.arange(m)[:, None] + idx).ravel()
    c = np.bincount(gid, minlength=m * g).reshape(m, g)
    s = np.bincount(gid, weights=y.ravel(), minlength=m * g).reshape(m, g)
    mu = y.mean(1, keepdims=True)
    r = S - c
    f = s - c * mu
    # Sums of leave-one-out predictions when excluding an observation
    # from this group or from any other group, centered by the prefix mean.
    own = (c - 1 - a / (n - 1)) * f / np.maximum(a, c - 1 + a)
    rest = ((n - c) + a / (n - 1)) * f / (c + a)
    correction = (r * (own + rest) - (S.sum() - n) * own).sum(1) / (n * S.sum())
    return mu[:, 0] + correction


def block_change(z, t, k):
    n = PREFIX[t]
    if k <= n:
        return np.zeros(len(z))
    raw = z[:, :k].reshape(len(z), -1, 12)
    s = raw.sum(2)
    sq = (raw**2).sum(2)
    prefix = z[:, :n].sum(1)
    borderline = np.zeros(len(z), dtype=bool)
    possible = 0
    avg = 0
    for order in permutations(range(k // 12)):
        first = s[:, order[0]] + s[:, order[1]]
        left = sq[:, order[0]] + sq[:, order[1]] - first**2 / 24 - 24 * 23 * t * t
        ss = first + s[:, order[2]]
        right = sq[:, order[0]] + sq[:, order[1]] + sq[:, order[2]] - ss**2 / 36 - 36 * 35 * t * t
        borderline |= (abs(left) < 1e-8) | (abs(right) < 1e-8)
        good = (left > 0) & ((right > 0) == (k == 48))
        if n == 30:
            first = first + raw[:, order[2], :6].sum(1)
        if n == 36:
            first = ss
        possible = possible + good.astype(int)
        avg = avg + first * good
    if not (possible[~borderline] > 0).all():
        raise ValueError('No admissible permutation.')
    change = (avg / np.maximum(possible, 1) - prefix) / n
    for j in np.flatnonzero(borderline):
        change[j] = permutation_change(z[j].tolist(), t, k)
    return change


def predict(y, z, ids, sizes, t, k):
    n = PREFIX[t]
    if z.shape[1] != k or y.shape[1] != n:
        raise ValueError('Inconsistent observation budget.')
    total = int(sizes.sum())
    maker = np.repeat(np.arange(len(sizes)), sizes)
    mean, sd = y.mean(1), y.std(1, ddof=1)
    change = block_change(z, t, k)
    inv = inventory_center(y, maker[ids[:, :n]], sizes) + 0.5 * change
    org = prev.rule.external_radius(sd, n, total)
    yield 'external_mean', mean, mean, org
    for method, c in [('blocks', mean + change), ('inventory', inv)]:
        shift, h = adjustment(sd, n, total, t, k, method == 'inventory')
        yield method, c, c + shift, h
        yield method + '_stop', c + shift, c + shift, h


def evaluate(f, triples, sizes, ids, cols, t, required=None, width='base', extra=None):
    n = PREFIX[t]
    z = triples[ids, cols]
    ns = prev.stops(z, t)
    if required and np.any(ns != required):
        raise ValueError('Stop mismatch.')
    for k in (24, 36, 48):
        mask = ns == k
        if not mask.any():
            continue
        selected = ids[mask, :n]
        y = f[selected]
        scores = z[mask, :k]
        options = list(predict(y, scores, selected, sizes, t, k))
        if extra is not None:
            options.extend(extra(y, scores, len(f), t, k))
        for m, center, mid, h in options:
            if width != 'base' and m.startswith('inventory'):
                h = compact(h, k) if width == 'compact' else adaptive(h, t, k)
                m = m.replace('inventory', width)
            truth = f.mean()
            err = center - truth
            ok = np.isfinite(center) & np.isfinite(mid) & np.isfinite(h) & (h > 0)
            hits = ok & (abs(mid - truth) <= h)
            yield k, m, np.array(
                [
                    len(h),
                    hits.sum(),
                    (~ok).sum(),
                    err.sum(),
                    err @ err,
                    (2 * h).sum(),
                    y.std(1, ddof=1).sum(),
                    (mid - truth > h).sum(),
                    (mid - truth < -h).sum(),
                    (abs(center - truth) <= h).sum(),
                ]
            )


def rare_job(args):
    label, f, x, sizes, i, t, k, j, width, seeds, extra, count = args
    seed = seeds[label] * 100 + 10 * i + j
    ids, cols, proposed = conditional(x, t, k, seed, count)
    return (i, label, t, k, seed, proposed, list(evaluate(f, x, sizes, ids, cols, t, k, width, extra)))


def replay(frames, sizes, workers, width='base', study=None, *, batches=10, count=COUNT):
    seeds, prefix = MODES[width] if study is None else (study.seeds, '')
    save = write if study is None else study.write
    extra = None if study is None else study.extra
    methods = METHODS if study is None else (*METHODS, *study.methods)
    from collections import defaultdict

    def bucket():
        return np.zeros(10)

    bank = defaultdict(bucket)
    jobs = [
        (s, f, x, sizes[i] if isinstance(sizes, tuple) else sizes, i, t, k, j, width, seeds, extra, count)
        for j, (t, k) in enumerate(RARE)
        for i, (f, x) in enumerate(frames)
        for s in seeds
    ]
    proposals = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tails = pool.map(rare_job, jobs)
        for i, (f, x) in enumerate(frames):
            totals = sizes[i] if isinstance(sizes, tuple) else sizes
            for s, seed in seeds.items():
                for j in range(batches):
                    ids, cols = prev.draw(len(f), seed * 100 + 50 + j, 10000)
                    for t in PREFIX:
                        for k, m, values in evaluate(f, x, totals, ids, cols, t, width=width, extra=extra):
                            bank[i, s, t, k, m, 'ordinary'] += values
        for i, s, t, k, seed, proposed, rows in tails:
            proposals.append(
                dict(
                    panel=LABELS[i], sample=s, target=t, stop=k, seed=seed, proposals=proposed, accepted=count
                )
            )
            for stop, m, values in rows:
                if k != stop or values[0] != count:
                    raise ValueError('Incomplete rare sample.')
                bank[i, s, t, k, m, 'conditional'] += values
    save(prefix + 'external_proposals', proposals)
    table = []
    for i, p in enumerate(LABELS):
        for sample in (*seeds, 'pooled'):
            streams = list(seeds) if sample == 'pooled' else [sample]
            for t, n in PREFIX.items():
                for m in methods:
                    if width != 'base':
                        m = m.replace('inventory', width)

                    def get(k, kind, i=i, t=t, m=m, streams=streams):
                        return sum(bank[i, s, t, k, m, kind] for s in streams)

                    regular = [get(k, 'ordinary') for k in (24, 36, 48)]
                    size = sum(v[0] for v in regular)
                    if size != len(streams) * batches * 10000:
                        raise ValueError('Incomplete ordinary sample.')
                    counts = [int(v[0]) for v in regular]
                    for k in ('all', 24, 36, 48):
                        kind = 'conditional' if (t, k) in RARE else 'ordinary'
                        part = get(k, kind) if k != 'all' else sum(regular)
                        trials, hits, invalid, bias, squares, total_width, sd, above, below, symmetric = part
                        if not trials:
                            raise ValueError('Missing stratum.')
                        boards = (
                            max(n, k)
                            if k != 'all'
                            else sum(max(n, j) * v for j, v in zip((24, 36, 48), counts)) / size
                        )
                        table.append(
                            dict(
                                panel=p,
                                sample=sample,
                                target=t,
                                stop=k,
                                method=m,
                                kind=kind,
                                trials=int(trials),
                                hits=int(hits),
                                invalid=int(invalid),
                                coverage_pct=100 * hits / trials,
                                simultaneous_low_pct=lower(hits, trials, 8 if k == 'all' else 24),
                                bias_pp=bias / trials,
                                rmse_pp=np.sqrt(squares / trials),
                                width_pp=total_width / trials,
                                sd_pp=sd / trials,
                                above=int(above),
                                below=int(below),
                                centered_hits=int(symmetric),
                                stopped24=counts[0],
                                stopped36=counts[1],
                                stopped48=counts[2],
                                peak=max(n, k) if k != 'all' else 48,
                                boards=boards,
                                records=9 * n + 3 * (boards - n),
                            )
                        )
    save(prefix + 'external', table)


def run(path, workers, width='base', study=None):
    prev.verify()
    audit, first, later = prev.authentimem(path)
    sizes = {}
    for r in audit:
        sizes[r['maker']] = sizes.get(r['maker'], 0) + r['devices']
    if [r['maker'] for r in audit] != sorted(r['maker'] for r in audit):
        raise ValueError('Check the order of inventory groups.')
    frames = [prev.prepare(x)[:2] for x in (first, later)]
    replay(frames, np.array(list(sizes.values())), workers, width, study)
    if study is not None:
        study.stress(frames)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--width', choices=tuple(MODES), default='base')
    args = parser.parse_args()
    run(args.data, args.workers, args.width)
