"""Matched XMC replay with identical allocations and crossed center/width checks."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import bridge48_study as prev
import scale48_fit as fit
import scale48_method as rule
from bridge48_study import assignments, boot, budget, EXTRA, old, rare, taltech

SEEDS = dict(fresh=20290711, confirm=20290721)
TAIL = dict(fresh=20290731, confirm=20290741)
LOCK = {
    'src/scale48_fit.py': 'fab86b1e7db86fbc98deb8e7b509a1a6ba9ff368e6ea876e53b532d81ff26821',
    'src/scale48_method.py': '10f093c6a406268c73ebe972a02bbef105df7ebca4b6663e65f93b54a678216f',
    'src/scale48.json': '9c0da8695d207682b98cbd2f8ad112d43eab0efd715137754515c959b6a87cff',
    'src/bridge48_study.py': 'a96d200b11406281d8f3c337c35d584677a279c78615924aee7c3616003107af',
    'src/bridge48_report.py': 'a383a57fc76edd18631202f2651ad424f095c7e969b484e5a94626caa41b062f',
    'validation/SCALE48_PLAN.md': '90102aa1a03f7a808bb9b680c56404d13bed5882cc820e1b6bc65a734d5137d3',
    'results/bridge48/xmc.csv': 'e49a63baacaf20395b256dc3e56e4d67d5a6a2f848d31088d69f58673b466d45',
    'results/bridge48/extra.csv': 'e6fdd43d99361aca557a3da5f5022f3c349934d48f9a6c8877e60009e1a64103',
    'results/bridge48/diagnosis.csv': 'b14727c1be4e2d8160c735ede2dd740f54fec26cab0f8e74785afc550a67cfef',
    'results/bridge48/summary.csv': '36f2257dfdb0e981165f43415324d2135d387a5aae45904c8af7a48b9f10467e',
}


def verify():
    prev.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def predict(panel, window, ids, y, med, z, v, residual, t, ns):
    out = prev.predict(panel, window, ids, y, med, z, v, residual, t, ns)
    terms = rule.old.old.old.old.terms(ns,t,*fit.base.base.base.base.components(y,med,z,v,residual))
    q = fit.base.base.base.base.profile(panel, window)
    extra = fit.base.base.base.profile(panel, window)
    shape = fit.base.base.profile(panel, window)
    pairs = fit.base.profile(panel, window)
    tails = fit.profile(panel, window)
    d = y-med[:,None]
    names = ('joint',panel,window)
    b = np.array([rule.models()[s] for s in names])
    predicted = b[:,:22]@np.stack(np.broadcast_arrays(*terms))
    for (_,method),estimate,c in zip(rule.PAIRS,predicted,b,strict=True):
        base = (c[22:32]@q + c[42:48]@extra[:6] + c[61:72]@shape
                + c[72:77]@pairs + c[77:]@tails)[ids]
        base += d*(c[32:37]@q[:5] + c[48:61]@extra[6:])[ids]
        base += z*(c[37:42]@q[:5])[ids]
        out[method] = med+estimate+base.mean(1)
    return out


def intervals(panel, window, frame, boards, selected, variances, t, ns):
    n = rule.PREFIX[t]
    ids = boards[:, :n]
    y, v = frame[ids], variances[ids]
    med = np.median(y, axis=1)
    noise = (y*(100-y)).mean(1)/(n*rule.prior.BITS)
    _, var = rule.prior.old.old.anchor(n, t, ns, med)
    half = rule.prior.old.old.base.base.Z*np.sqrt(var+noise)*rule.old.old.old.WIDTH*rule.old.old.FACTOR
    z = selected[:, :n]-y
    residual = (rule.prior.old.weight(y, med[:,None], v)*z).mean(1)
    estimates = predict(panel, window, ids, y, med, z, v, residual, t, ns)
    return {m:np.stack([c-frame.mean(),half*rule.FACTORS.get(m,1.)]) for m,c in estimates.items()}


def scores(bank, panel, sample, target, stop, mask):
    for (before,_), (control,method) in zip(rule.old.PAIRS,rule.PAIRS,strict=True):
        group = {'adjusted':bank[control],before:bank[before],method:bank[method]}
        for row in prev.prev.prev.prev.scores(group, panel, sample, target, stop, mask):
            if row['method'] == 'adjusted':
                row['method'] = control
            e,w = bank[row['method']][:,mask]
            other = bank[control if row['method']==method else method][1,mask]
            valid = (other > 0) & np.isfinite(other) & np.isfinite(e)
            row['cross_hits'] = int((valid & (abs(e)<=other)).sum())
            yield row


def combine(rows,label='pooled'):
    def key(r):
        return r['panel'],r['target'],r['stop'],r['method']
    crossed = defaultdict(int)
    for row in rows:
        crossed[key(row)] += row['cross_hits']
    merged = prev.combine(rows,label)
    for row in merged:
        row['cross_hits'] = crossed[key(row)]
        row['cross_pct'] = 100*row['cross_hits']/row['trials']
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
                bills.extend(dict(ref, method=name) for name in ('bridge', 'scale'))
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
