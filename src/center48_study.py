"""Paired XMC replay on identical assignments, bit samples and record requests."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import balance48_rare as rare
import balance48_study as old
import center48_method as rule

boot, budget, taltech = old.boot, old.budget, old.taltech
SEEDS = dict(fresh=20281211, confirm=20281221)
TAIL = dict(fresh=20281231, confirm=20281241)
EXTRA = tuple('block_%02d' % j for j in (2, 3, 5, 6, 7, 9, 10))
LOCK = {
    'src/center48_method.py':'f3340dfb758c27f8f0001b683d7265466708e59929e8a4f617e4b91ae98d608b',
    'validation/CENTER48_PLAN.md':'73d714d3f56298ab93848c842e3996a78dfd3a66a250288b99d084d0b6fd8fa5',
    'src/balance48_study.py':'f72424b3750b56e5153297bf772f9c90e7b178bab6a478bdc47d904e68083be8',
    'src/balance48_rare.py':'d93f643e4fe49bd1e2ddead91aa579ed6f9d89ea3cc555e862c8fa30571add88',
    'src/balance48_filter.cpp':'91a650301661eabe535515230c80ae5a483a86df932871a5ba78014b4e139c8b',
    'results/balance48/xmc.csv':'d13b4a847b11f8f8bdd48c366586118550005bab9903fddf91ada22af0609058'
}


def verify():
    old.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


@lru_cache(None)
def table(panel, block):
    with np.load(boot.DATA/(panel.lower()+'.npz')) as data:
        index = data['windows'].tolist().index(block)
        pairs = data['counts'][:, index].astype(float)*100/boot.metadata(panel)['bits']
    triples = pairs[:, boot.TRIPLE_PAIRS].mean(2)
    frame = pairs.mean(1)
    if not np.allclose(triples.mean(1), frame, rtol=0, atol=1e-12):
        raise ValueError('Triple randomization does not recover the full pair mean.')
    return frame, triples, triples.var(1)


def assignments(panel, block, boards, columns):
    frame, triples, variances = table(panel, block)
    selected = triples[boards, columns]
    if block in old.WINDOWS:
        reference, stops = old.study.disjoint(panel, block, boards, columns)
        np.testing.assert_array_equal(reference, frame)
    else:
        # Additional windows can share positions with no_first. Keep them separate.
        stops = {t: np.full(len(boards), 48, dtype=np.int16) for t in rule.old.base.PREFIX}
        for n in (36, 24):
            se = selected[:, :n].std(1, ddof=1)/math.sqrt(n)
            for t in stops:
                stops[t][se <= t] = n
                for i in np.flatnonzero(abs(se-t) < 1e-11):
                    stops[t][i] = budget.relative.observe(selected[i].tolist(), t).boards
    return frame, selected, variances, stops


def intervals(frame, boards, selected, variances, seed, t, ns):
    n = rule.old.base.prefix(len(frame), t)
    ids = boards[:, :n]
    y = frame[ids]
    med, full = np.median(y, axis=1), y.mean(1)
    rng = np.random.default_rng([seed, len(frame), n, 925])
    sampled = rng.binomial(rule.BITS, y/100).mean(1)*100/rule.BITS
    noise = (y*(100-y)).mean(1)/(n*rule.BITS)
    before, width = rule.old.old.nearby(len(frame), t, ns, sampled, med, y.std(1, ddof=1), noise)
    anchor, var = rule.old.anchor(n, t, ns, med)
    half = rule.old.base.base.Z*np.sqrt(var+noise)
    fluctuation = sampled-full
    difference = selected[:, :n]-y
    weights = rule.weight(y, med[:, None], variances[ids])
    truth = frame.mean()
    bank = dict(nearby=np.stack([before-truth, width]),
                balanced=np.stack([anchor+fluctuation-truth, half]))
    for name, residual in [('plain', 0.), ('uniform', difference.mean(1)),
                            ('weighted', (weights*difference).mean(1))]:
        shift = rule.correction(anchor, full, fluctuation, half, residual)
        bank[name] = np.stack([anchor+shift-truth, half])
    return bank


def scores(bank, panel, sample, target, stop, mask):
    baseline = bank['balanced'][0, mask]
    # Preserve the established paired coverage fields relative to nearby.
    rows = old.scores(bank, panel, sample, target, stop, mask)
    for r in rows:
        err = bank[r['method']][0, mask]
        diff = err-baseline
        r.update(bias_delta_pp=diff.mean(), delta_second_moment=(diff**2).mean(),
                 bias_delta_mcse_pp=diff.std(ddof=1)/math.sqrt(len(diff)))
    return rows


def combine(rows, label='pooled'):
    def key(r):
        return r['panel'], r['target'], r['stop'], r['method']
    totals = {}
    for r in rows:
        totals.setdefault(key(r), []).append(r)
    merged = old.combine(rows, label)
    for row in merged:
        n = row['trials']
        for field in ('bias_delta_pp', 'delta_second_moment'):
            row[field] = math.fsum(v['trials']*v[field] for v in totals[key(row)])/n
        variance = row['delta_second_moment']-row['bias_delta_pp']**2
        row['bias_delta_mcse_pp'] = math.sqrt(max(0., variance)/(n-1))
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
                n = rule.old.base.prefix(len(frame), t)
                union = base.copy()
                union[:, :n] |= np.bitwise_or.reduce(budget.TRIPLE_MASK)
                boards_used, cycles, bill = old.invoice(panel, block, union)
                ref = next(r for r in prices if r['method'] == 'balanced')
                if (int(boards_used.max()) != ref['peak'] or cycles.mean() != ref['cycles']
                        or bill.mean() != ref['cost'] or budget.COUNT[union].sum(1).mean() != ref['records']):
                    raise ValueError('Acquisition costs changed.')
                bills.append(dict(ref, method='weighted'))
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
        batches = (6,) if extra else range(6)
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
