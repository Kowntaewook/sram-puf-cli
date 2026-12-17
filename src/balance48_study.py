"""Paired replays on both years of consecutive starts. Export only summaries."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

import numpy as np

import balance48_method as rule
import transfer48_replay as prior

study, boot, taltech = prior.study, prior.boot, prior.taltech
budget = study.b
PANELS = ('XMC2016', 'XMC2015')
WINDOWS = ('block_04', 'block_08', 'block_11')
SEEDS = dict(fresh=20281111, confirm=20281121)


def verify():
    prior.verify()
    taltech.check_hash(boot.ROOT/'src/transfer48_replay.py',
                       '7d76bd03b0475fa3a3a6ccaa443962fb5ed1677b053e4125b1698e9131bb6bb6')
    taltech.check_hash(boot.ROOT/'src/balance48_method.py',
                       'bfb2ae048847e2aaa0d3f6ed4859f6058b159ae01ec4c0657f269ec82c05705b')
    taltech.check_hash(boot.ROOT/'validation/BALANCE48_PLAN.md',
                       'b404031881ec754d32c9b3aca1ea7d8f4eea5b314e43404baef13415004e8200')


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def intervals(frame, boards, seed, t, ns):
    n = rule.base.prefix(len(frame), t)
    y = frame[boards[:, :n]]
    med, full = np.median(y, axis=1), y.mean(1)
    bits = rule.old.SHORT_BITS
    rng = np.random.default_rng([seed, len(frame), n, 915])
    observed = rng.binomial(bits, y/100).mean(1)*100/bits
    noise = (y*(100-y)).mean(1)/(n*bits)
    orig, width = rule.old.nearby(len(frame), t, ns, observed, med, y.std(1, ddof=1), noise)
    c, w = rule.balanced(n, t, ns, med, full, observed, noise)
    loc, var = rule.anchor(n, t, ns, med)
    truth = frame.mean()
    def pack(center, half):
        return np.stack([center-truth, half])
    return dict(nearby=pack(orig, width), recentered=pack(c, width),
                anchor=pack(loc, rule.base.base.Z*np.sqrt(var)), balanced=pack(c, w))


def scores(bank, panel, sample, target, stop, mask):
    ref, half = bank['nearby'][:, mask]
    baseline = (half > 0) & (abs(ref) <= half)
    rows = []
    for name, pair in bank.items():
        err, w = pair[:, mask]
        valid = np.isfinite(err) & np.isfinite(w) & (w > 0)
        hit = valid & (abs(err) <= w)
        n, count = len(err), int(hit.sum())
        delta = hit.astype(int)-baseline
        rows.append(dict(sample=sample, panel=panel, target=target, stop=stop, method=name,
                         trials=n, hits=count, **budget.ci.coverage(count, n),
                         invalid=int((~valid).sum()), width_pp=2*w.mean(),
                         bias_pp=err.mean(), rmse_pp=np.sqrt(np.mean(err**2)),
                         estimate_low_pct=100*((err < -w) & valid).mean(),
                         estimate_high_pct=100*((err > w) & valid).mean(),
                         gained=int((delta > 0).sum()), lost=int((delta < 0).sum()),
                         delta_pp=100*delta.mean(), paired_mcse_pp=100*delta.std(ddof=1)/np.sqrt(n),
                         sparse=int(n < budget.ci.MIN_CELL), exceed_pct=100*(abs(err) > target).mean()))
    return rows


def combine(rows, label='pooled'):
    parts = study.pooler.aggregate(rows)
    for r in parts:
        r['sample'] = label
        r['invalid'] = sum(a['invalid'] for a in rows if all(
            a[k] == r[k] for k in ('panel', 'target', 'stop', 'method')))
    return parts


def invoice(panel, window, masks):
    slots = (masks != 0).sum(1)
    if masks.shape[1] != 48 or np.any(slots > 48):
        raise ValueError('Measurement exceeds board limit.')
    indices = [0, *boot.metadata(panel)['windows'][window]]
    lengths = np.array([indices[i.bit_length()] for i in range(512)])[masks]
    cycles = lengths.sum(1)
    if panel == 'XMC2015':
        return slots, cycles, cycles
    plan = budget.plan
    cfg = plan.inputs('base')
    sec, hours = cfg['xmc_seconds'], cfg['xmc_hours_per_day']
    days = np.ones(len(slots), dtype=int)
    for i in np.flatnonzero(cycles*sec > 3600*hours):
        days[i] = plan.session_days(lengths[i, masks[i] != 0].tolist(), sec, hours)
    keys, ix = np.unique(np.stack([slots, cycles, days], axis=1), axis=0, return_inverse=True)
    bills = [plan.bill(panel, 'base', *map(int, key))[0] for key in keys]
    return slots, cycles, np.asarray(bills)[ix.ravel()]


def costs(panel, window, seed, sample, t, ns, cols):
    count = min(1250, len(ns))
    base = budget.baseline(panel, cols[:count], ns[:count])
    masks = np.array([sum(1 << j for j in group) for group in combinations(range(9), 7)])
    fixed = base.copy()
    fixed[:, :46] |= np.random.default_rng([seed, 916]).choice(masks, (count, 46)).astype(fixed.dtype)
    audit = base.copy()
    audit[:, :rule.base.prefix(boot.metadata(panel)['boards'], t)] = 511
    rows = []
    start = invoice(panel, window, base)[2]
    for method, union in [('fixed46', fixed), ('nearby', audit), ('balanced', audit)]:
        boards, cycles, bill = invoice(panel, window, union)
        delta = bill-start
        rows.append(dict(sample=sample, panel=panel+'_'+window, target=t, method=method,
                         unit='KRW' if panel == 'XMC2016' else 'cycles', trials=count,
                         peak=int(boards.max()), boards=boards.mean(), cycles=cycles.mean(),
                         records=budget.COUNT[union].sum(1).mean(), cost=bill.mean(),
                         added=delta.mean(), added_mcse=delta.std(ddof=1)/np.sqrt(count)))
    return rows


def batch(job, size=200000):
    p, sample, j = job
    seed = SEEDS[sample]*100+j
    if p == 'XMC2015':
        boards, cols, _ = study.fit.draw15(seed, size)
    else:
        boards, cols = budget.draw(p, seed, size)
    rows, prices = [], []
    for block in WINDOWS:
        frame, stops = study.disjoint(p, block, boards, cols)
        for t, ns in stops.items():
            bank = intervals(frame, boards, seed, t, ns)
            for stop, mask in study.old.strata(ns):
                rows.extend(scores(bank, p+'_'+block, j, t, stop, mask))
            prices.extend(costs(p, block, seed, sample+'-'+str(j), t, ns, cols))
    return sample, rows, prices


def run(workers):
    verify()
    jobs = [(p, sample, j) for p in PANELS for sample in SEEDS for j in range(6)]
    groups = {s: [] for s in SEEDS}
    bills = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for sample, rows, prices in pool.map(batch, jobs):
            groups[sample].extend(rows)
            bills.extend(prices)
    result = [r for s, group in groups.items() for r in combine(group, s)]
    write('ordinary', result + combine(result))
    write('cost', bills)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    run(parser.parse_args().workers)
