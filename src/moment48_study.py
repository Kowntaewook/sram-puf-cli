"""Paired replay of a deterministic center and refits at a smaller width."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import math
from statistics import NormalDist
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import moment48_fit as fit
import moment48_method as rule
import tail48_study as prev
from tail48_study import assignments, boot, budget, EXTRA, old, rare, taltech

SEEDS = dict(fresh=20290211, confirm=20290221)
TAIL = dict(fresh=20290231, confirm=20290241)
LOCK = {
    'src/moment48_fit.py': '926ffdfe557177cdf195a425aa619b6f59d373172e8f2ee240e01c561c10ec11',
    'src/moment48_method.py': 'edf7ccd9ec8c2f9f944cd133bfbbbee5968078089372cf61c55b6721d8005c92',
    'src/moment48.json': '28afaeb73d1d98144df8068df8a06da928b018044c577653ed90e34945ad2868',
    'validation/MOMENT48_PLAN.md': '7813f0487f6b485b92a54a56749f2846acfef0d178a5954f2e4fa65f67fda8e1',
    'src/tail48_study.py': 'ee74948219ba76e1fbe914bd30bf88b3070df856dc464b76898d38ab1f6c3937',
    'results/tail48/diagnosis.csv': '906aefa672d8b2c7ecfa69e23b0815fdf6e2848ee92c97236f58821e8e1d8d5f',
    'results/tail48/xmc.csv': 'd6c279401216b16db5f16a2e2c674436ab6143ead32aa7b6d30ae2434c24466e',
    'results/tail48/extra.csv': '7d6ef1b330ba94203c746b03757a3b3747bb2a5fa3851d4ceec763efd747995a',
}


def verify():
    prev.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def predict(panel, window, ids, y, med, z, v, residual, t, ns):
    """Project board profiles once per model, then average within each reserved prefix."""
    names = ('joint', panel, window)
    b = np.array([rule.models()[s] for s in names])
    common = rule.terms(ns,t,*fit.components(y,med,z,v,residual))
    predicted = b[:,:22]@np.stack(np.broadcast_arrays(*common))
    q = fit.profile(panel, window)
    d = y-med[:,None]
    out = {}
    for method,estimate,c in zip(('joint','omit_year','omit_window'),predicted,b):
        base = (c[22:32]@q)[ids]
        base += d*(c[32:37]@q[:5])[ids]
        base += z*(c[37:]@q[:5])[ids]
        out[method] = med+estimate+base.mean(1)
    return out


def intervals(panel, window, frame, boards, selected, variances, seed, t, ns):
    n = rule.prior.old.old.base.prefix(len(frame), t)
    ids = boards[:, :n]
    y = frame[ids]
    med, full = np.median(y, axis=1), y.mean(1)
    rng = np.random.default_rng([seed, len(frame), n, 925])
    sampled = rng.binomial(rule.prior.BITS, y/100).mean(1)*100/rule.prior.BITS
    noise = (y*(100-y)).mean(1)/(n*rule.prior.BITS)
    anchor, var = rule.prior.old.old.anchor(n, t, ns, med)
    half = rule.prior.old.old.base.base.Z*np.sqrt(var+noise)
    fluctuation = sampled-full
    difference = selected[:, :n]-y
    weights = rule.prior.old.weight(y, med[:, None], variances[ids])
    residual = (weights*difference).mean(1)
    shift = rule.prior.old.correction(anchor, full, fluctuation, half, residual)
    core, tail = rule.prior.adjustments(t, ns, med, full, anchor, half, fluctuation, residual,
                                  ((y-med[:, None])**2).sum(1), variances[ids].sum(1))
    deterministic, _ = rule.prior.adjustments(t, ns, med, full, anchor, half,
                                             np.zeros(len(ns)), residual,
                                             ((y-med[:,None])**2).sum(1), variances[ids].sum(1))
    fixed = rule.prior.old.correction(anchor, full, 0., half, residual)
    estimates = predict(panel, window, ids, y, med, difference, variances[ids], residual, t, ns)
    truth = frame.mean()
    return dict(weighted=np.stack([anchor+shift-truth, half]),
                adjusted=np.stack([anchor+shift+core+tail-truth, half]),
                deterministic=np.stack([anchor+fixed+deterministic-truth, half]),
                **{m: np.stack([center-truth, half*rule.WIDTH]) for m,center in estimates.items()})


def scores(bank, panel, sample, target, stop, mask):
    # The original scorer calls its reference 'nearby'. Both paired deltas use adjusted.
    baseline = bank['adjusted'][0,mask]
    named = {('nearby' if m == 'adjusted' else m): v for m,v in bank.items()}
    rows = old.scores(named, panel, sample, target, stop, mask)
    for row in rows:
        if row['method'] == 'nearby':
            row['method'] = 'adjusted'
        err = bank[row['method']][0,mask]
        diff = err-baseline
        mse = diff*(err+baseline)
        row.update(bias_delta_pp=diff.mean(), delta_second_moment=(diff**2).mean(),
                   mse_delta=mse.mean(), mse_second_moment=(mse**2).mean())
    return rows


def combine(rows, label='pooled'):
    def key(r):
        return r['panel'], r['target'], r['stop'], r['method']
    totals = defaultdict(list)
    for r in rows:
        totals[key(r)].append(r)
    merged = prev.previous.combine(rows, label)
    z = NormalDist().inv_cdf(1-.05/176)
    for row in merged:
        block = totals[key(row)]
        n = row['trials']
        for field in ('mse_delta','mse_second_moment'):
            row[field] = math.fsum(v['trials']*v[field] for v in block)/n
        variance = row['mse_second_moment']-row['mse_delta']**2
        p = row['hits']/n
        low = (p+z*z/(2*n)-z*math.sqrt((p*(1-p)+z*z/(4*n))/n))/(1+z*z/n)
        row.update(mse_delta_mcse=math.sqrt(max(0.,variance)/(n-1)),
                   observed95=int(100*row['hits'] >= 95*n), lower95=int(row['low_pct'] >= 95),
                   simultaneous_low_pct=100*low, simultaneous95=int(low >= .95))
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
            bank = intervals(panel, block, frame, boards, selected, variances, seed, t, ns)
            for stop, mask in old.study.old.strata(ns):
                rows.extend(scores(bank, panel+'_'+block, j, t, stop, mask))
                if extra:
                    break
            if not extra:
                # The control requires only the already reserved prefix and its triple labels.
                prices = old.costs(panel, block, seed, sample+'-'+str(j), t, ns, cols)
                bills.extend(r for r in prices if r['method'] in ('fixed46', 'balanced'))
                base = budget.baseline(panel, cols[:1250], ns[:1250])
                n = rule.prior.old.old.base.prefix(len(frame), t)
                union = base.copy()
                union[:, :n] |= np.bitwise_or.reduce(budget.TRIPLE_MASK)
                boards_used, cycles, bill = old.invoice(panel, block, union)
                ref = next(r for r in prices if r['method'] == 'balanced')
                if (int(boards_used.max()) != ref['peak'] or cycles.mean() != ref['cycles']
                        or bill.mean() != ref['cost'] or budget.COUNT[union].sum(1).mean() != ref['records']):
                    raise ValueError('Acquisition costs changed.')
                bills.extend(dict(ref, method=name) for name in ('weighted', 'adjusted', 'joint'))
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
        bank = intervals(panel, block, frame, boards[ids], selected[ids], variances, seed, .5, stops[.5][ids])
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
                individual = [r for s in TAIL for r in combine([r for r in rows if r['sample']==s], s)]
                write('rare', individual+combine(individual))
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
