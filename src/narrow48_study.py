"""Paired XMC replays with shape features at reduced width."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import stable48_study as prev
import narrow48_fit as fit
import narrow48_method as rule
from stable48_study import assignments, boot, budget, combine, EXTRA, old, rare, taltech

SEEDS = dict(fresh=20290411, confirm=20290421)
TAIL = dict(fresh=20290431, confirm=20290441)
LOCK = {
    'src/narrow48_fit.py': '1d8ccd04cfd5a1f74afec22b55a3489380a8c5f1133e501b07540e5064c2c7cd',
    'src/narrow48_method.py': '0785f23ed5b2500b7c667423f6af3eabd50aec9a36186713ea4c18914a60c189',
    'src/narrow48.json': '09bf2bb5c543d85a9fd223982cc2b58732afd229600a4e4f8c9f93204aa327b7',
    'validation/NARROW48_PLAN.md': '9974239ce24827cb00f8d4bb06bf37daa4269ff81f13e4ba95d584daa0d5a708',
    'src/stable48_study.py': '7feb9e35874462e568929b6c86d6ac6772cd1b32143b6704e9e3de7576bc7458',
    'src/stable48_report.py': 'cafdf59910754b81f3f079b901d87c71e7bc80c997737fd62bd6318aace5b59e',
    'results/stable48/xmc.csv': 'eecf44d0bc86af9a2f7bab40fc83f7a2cdc7ca8526f7092f6e966bdcbd1f7518',
    'results/stable48/extra.csv': '0f90545e563e85e739aeade2c54f821d49e6094f5258dbb303d38376990aafa2',
    'results/stable48/diagnosis.csv': '690015a25d8ba5f20be105ca2a70b0d091d826d2d3f6740bf48cf49f4c105cc7',
}


def verify():
    prev.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def predict(panel, window, ids, y, med, z, v, residual, t, ns):
    names = ('joint', panel, window)
    # Score both families with the same 61 input terms and 11 extra terms.
    controls = [rule.old.models()[s]+[0.]*(rule.SIZE-rule.old.SIZE) for s in names]
    b = np.array(controls+[rule.models()[s] for s in names])
    common = rule.old.old.terms(ns,t,*fit.base.base.components(y,med,z,v,residual))
    predicted = b[:,:22]@np.stack(np.broadcast_arrays(*common))
    q = fit.base.base.profile(panel, window)
    extra = fit.base.profile(panel, window)
    shape = fit.profile(panel, window)
    d = y-med[:,None]
    out = {}
    methods = [a for a,_ in rule.PAIRS]+[bname for _,bname in rule.PAIRS]
    for method, estimate, c in zip(methods,predicted,b,strict=True):
        base = (c[22:32]@q + c[42:48]@extra[:6] + c[61:]@shape)[ids]
        base += d*(c[32:37]@q[:5] + c[48:61]@extra[6:])[ids]
        base += z*(c[37:42]@q[:5])[ids]
        out[method] = med+estimate+base.mean(1)
    return out


def intervals(panel, window, frame, boards, selected, variances, t, ns):
    n = rule.prior.old.old.base.prefix(len(frame), t)
    ids = boards[:, :n]
    y, v = frame[ids], variances[ids]
    med = np.median(y, axis=1)
    # Both centers are deterministic. The original 160-bit variance stays in the width.
    noise = (y*(100-y)).mean(1)/(n*rule.prior.BITS)
    _, var = rule.prior.old.old.anchor(n, t, ns, med)
    half = rule.prior.old.old.base.base.Z*np.sqrt(var+noise)*rule.old.WIDTH
    z = selected[:, :n]-y
    residual = (rule.prior.old.weight(y, med[:,None], v)*z).mean(1)
    estimates = predict(panel, window, ids, y, med, z, v, residual, t, ns)
    factors = {m:rule.FACTOR for _,m in rule.PAIRS}
    return {m:np.stack([c-frame.mean(),half*factors.get(m,1.)])
            for m,c in estimates.items()}


def scores(bank, panel, sample, target, stop, mask):
    # Use the scorer's reserved reference name separately within each matched pair.
    for control, method in rule.PAIRS:
        pair = {'adjusted':bank[control], method:bank[method]}
        for row in prev.prev.scores(pair, panel, sample, target, stop, mask):
            if row['method'] == 'adjusted':
                row['method'] = control
            yield row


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
            bank = intervals(panel, block, frame, boards, selected, variances, t, ns)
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
                bills.extend(dict(ref, method=name) for name in ('stable', 'narrow'))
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
        bank = intervals(panel, block, frame, boards[ids], selected[ids], variances, .5, stops[.5][ids])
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
