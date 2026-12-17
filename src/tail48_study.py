"""Paired replay of two disjoint adjustments on frozen XMC populations."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import math
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import center48_study as previous
from center48_study import assignments, boot, budget, EXTRA, old, rare, taltech
import tail48_method as rule

SEEDS = dict(fresh=20290111, confirm=20290121)
TAIL = dict(fresh=20290131, confirm=20290141)
LOCK = {
    'src/tail48_method.py': 'e9e5025d0a6b3dc5d106275d301580b31bdf3be435ad7ab6123fb8660600381c',
    'src/center48.py': 'fb0eb5972586077f490ccbc0c7ce7948028d9956c8084c261083f5e3a4e2983c',
    'src/center48_study.py': '4a412f30a289b3642e676cc52905b9450f0c043d2b2fcc66ff358cc899d6e70b',
    'validation/TAIL48_PLAN.md': 'b7b5fc1c4b98ff978b1cfe261a4fa2050010a4cf81aa383b33679b7ccc647ba9',
    'results/center48/xmc.csv': '5c23d4206713169455b0c256b61311bc833c5e9529896b422310d6223811c303',
    'results/center48/extra.csv': '712da122103a39bd1ab85971a682a460960f6b78c196acab7ca4a61cd7bfdf00',
}


def verify():
    previous.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def intervals(frame, boards, selected, variances, seed, t, ns):
    n = rule.old.old.base.prefix(len(frame), t)
    ids = boards[:, :n]
    y = frame[ids]
    med, full = np.median(y, axis=1), y.mean(1)
    rng = np.random.default_rng([seed, len(frame), n, 925])
    sampled = rng.binomial(rule.BITS, y/100).mean(1)*100/rule.BITS
    noise = (y*(100-y)).mean(1)/(n*rule.BITS)
    anchor, var = rule.old.old.anchor(n, t, ns, med)
    half = rule.old.old.base.base.Z*np.sqrt(var+noise)
    fluctuation = sampled-full
    difference = selected[:, :n]-y
    weights = rule.old.weight(y, med[:, None], variances[ids])
    residual = (weights*difference).mean(1)
    shift = rule.old.correction(anchor, full, fluctuation, half, residual)
    core, tail = rule.adjustments(t, ns, med, full, anchor, half, fluctuation, residual,
                                  ((y-med[:, None])**2).sum(1), variances[ids].sum(1))
    truth = frame.mean()
    errors = dict(balanced=anchor+fluctuation-truth, weighted=anchor+shift-truth,
                  core=anchor+shift+core-truth, tail=anchor+shift+tail-truth,
                  adjusted=anchor+shift+core+tail-truth)
    bank = {m: np.stack([err, half]) for m, err in errors.items()}
    return bank, (abs(fluctuation) > .75*half, full-anchor, residual)


def scores(replay, panel, sample, target, stop, mask):
    bank, (outer, gap, residual) = replay
    # The locked scorer calls its paired reference 'nearby'. Use weighted for both deltas.
    baseline = bank['weighted'][0, mask]
    named = {('nearby' if k == 'weighted' else k): v for k, v in bank.items()}
    rows = old.scores(named, panel, sample, target, stop, mask)
    outside = outer[mask]
    gap_mean, residual_mean = gap[mask].mean(), residual[mask].mean()
    for r in rows:
        if r['method'] == 'nearby':
            r['method'] = 'weighted'
        err, w = bank[r['method']][:, mask]
        diff = err-baseline
        r.update(bias_delta_pp=diff.mean(), delta_second_moment=(diff**2).mean(),
                 bias_delta_mcse_pp=diff.std(ddof=1)/math.sqrt(len(diff)),
                 tail_trials=int(outside.sum()), tail_misses=int((outside & (abs(err)>w)).sum()),
                 full_minus_anchor_pp=gap_mean, residual_pp=residual_mean)
    return rows


def combine(rows, label='pooled'):
    def key(r):
        return r['panel'], r['target'], r['stop'], r['method']
    totals = defaultdict(list)
    for r in rows:
        totals[key(r)].append(r)
    merged = previous.combine(rows, label)
    for row in merged:
        block = totals[key(row)]
        for field in ('tail_trials', 'tail_misses'):
            row[field] = sum(v[field] for v in block)
        for field in ('full_minus_anchor_pp', 'residual_pp'):
            row[field] = math.fsum(v['trials']*v[field] for v in block)/row['trials']
    return merged


def batch(job, size=200000):
    panel, sample, j, extra = job
    seed = SEEDS[sample]*100+j
    if panel == 'XMC2015':
        boards, cols, _ = old.study.fit.draw15(seed, size)
    else:
        boards, cols = budget.draw(panel, seed, size)
    rows, bills = [], []
    for block in EXTRA if extra else old.WINDOWS:
        frame, selected, variances, stops = assignments(panel, block, boards, cols)
        for t, ns in stops.items():
            bank = intervals(frame, boards, selected, variances, seed, t, ns)
            for stop, mask in old.study.old.strata(ns):
                rows.extend(scores(bank, panel+'_'+block, j, t, stop, mask))
                if extra:
                    break
            if not extra:
                # The control requires only the already reserved prefix and its triple labels.
                prices = old.costs(panel, block, seed, sample+'-'+str(j), t, ns, cols)
                bills.extend(r for r in prices if r['method'] in ('fixed46', 'balanced'))
                base = budget.baseline(panel, cols[:1250], ns[:1250])
                n = rule.old.old.base.prefix(len(frame), t)
                union = base.copy()
                union[:, :n] |= np.bitwise_or.reduce(budget.TRIPLE_MASK)
                boards_used, cycles, bill = old.invoice(panel, block, union)
                ref = next(r for r in prices if r['method'] == 'balanced')
                if (int(boards_used.max()) != ref['peak'] or cycles.mean() != ref['cycles']
                        or bill.mean() != ref['cost'] or budget.COUNT[union].sum(1).mean() != ref['records']):
                    raise ValueError('Acquisition costs changed.')
                bills.extend(dict(ref, method=name) for name in ('weighted', 'adjusted'))
    return sample, rows, bills


def conditional(exe, panel, sample, count=rare.COUNT):
    seed = TAIL[sample]*10+old.PANELS.index(panel)
    result = subprocess.run([exe, str(seed), str(count+32)], input=rare.payload(panel),
                            stdout=subprocess.PIPE, check=True)
    records = np.frombuffer(result.stdout, dtype=rare.RECORD)
    rows, totals = [], []
    lookup = np.full(512, -1, dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    for j, block in enumerate(old.WINDOWS):
        part = records[records['window'] == j]
        boards, perms = part['ids'], part['perm']
        if (len(part) != count+32 or np.any(np.diff(np.sort(boards, axis=1), axis=1) == 0)
                or np.any(np.sort(perms, axis=1) != np.arange(9))):
            raise ValueError('Invalid conditional allocation.')
        masks = budget.BITS[perms[:, boot.BLOCK]].sum(2)
        cols = np.tile(lookup[masks], (1, 4))
        frame, selected, variances, stops = assignments(panel, block, boards, cols)
        ids = np.flatnonzero(stops[.5] == 48)[:count]
        if len(ids) != count:
            raise ValueError('Not enough conditional draws.')
        bank = intervals(frame, boards[ids], selected[ids], variances, seed, .5, stops[.5][ids])
        name = panel+'_'+block
        rows.extend(scores(bank, name, sample, .5, 48, np.ones(count, bool)))
        totals.append(dict(panel=name, sample=sample, proposed=int(part['attempt'][ids[-1]]),
                           rejected_in_guard=int(ids[-1]+1-count), retained=count))
    return rows, totals


def run(mode, workers):
    verify()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        if mode == 'rare':
            with TemporaryDirectory() as tmp:
                exe = rare.build(tmp)
                jobs = [pool.submit(conditional, exe, p, s) for p in old.PANELS for s in TAIL]
                rows, proposals = [], []
                for job in jobs:
                    group, totals = job.result()
                    rows.extend(group)
                    proposals.extend(totals)
                write('rare', rows+combine(rows))
                write('proposals', proposals)
            return
        extra = mode == 'extra'
        batches = range(6, 12) if extra else range(6)
        jobs = [(p, s, j, extra) for p in old.PANELS for s in SEEDS for j in batches]
        groups = {s: [] for s in SEEDS}
        costs = []
        for sample, rows, prices in pool.map(batch, jobs):
            groups[sample].extend(rows)
            costs.extend(prices)
        result = [r for s, group in groups.items() for r in combine(group, s)]
        write(mode, result+combine(result))
        if costs:
            write('cost', costs)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('ordinary', 'rare', 'extra'))
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    run(args.mode, args.workers)
