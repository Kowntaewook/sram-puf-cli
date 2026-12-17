"""Paired full and held-out replays at the previous XMC interval width."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import moment48_study as prev
import stable48_fit as fit
import stable48_method as rule
from moment48_study import assignments, boot, budget, combine, EXTRA, old, rare, taltech

SEEDS = dict(fresh=20290311, confirm=20290321)
TAIL = dict(fresh=20290331, confirm=20290341)
LOCK = {
    'src/stable48_fit.py': '932b47c2530d0c38ea23903503d9d23778a2bb9f34c5e1e6602bdf6470e697c5',
    'src/stable48_method.py': '091c2ba20e21eb5b8f52570f9401cd94b4c690c0f0587c09b69e01973804cbf3',
    'src/stable48.json': '52737618c437a31d4075ad6887eda159114092f5da7ee37f9fe3076698d6dde8',
    'validation/STABLE48_PLAN.md': '62356d0404e54d0e27909c552268cacdfc540a001cfecd17ba8278deefa3d89d',
    'src/moment48_study.py': '591520557508b1183afaf6e44b2a931045f76bc1625c498980a51d6cc1fd7088',
    'src/moment48_report.py': '27ed4d54db2bd633307ad65ed78354c5dd76f4e3aefda1bbdd048952f031b7d1',
    'results/moment48/xmc.csv': '4c9b6f6f7b0e57d46604e51e4fac67eda601dac158bead06f53b2dde98433a83',
    'results/moment48/extra.csv': 'a48efd0b30bab1df656ce23a0d6bde00522472c8b2f93a22b48bff7a72c75ffa',
    'results/moment48/diagnosis.csv': '5ea1c41e0838443a4ec9237a7e70b821cbd603ee4be016db23c7231b5d08a722',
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
    b = np.array([rule.models()[s] for s in names])
    common = rule.old.terms(ns,t,*fit.base.components(y,med,z,v,residual))
    predicted = b[:,:22]@np.stack(np.broadcast_arrays(*common))
    q = fit.base.profile(panel, window)
    extra = fit.profile(panel, window)
    d = y-med[:,None]
    out = prev.predict(panel, window, ids, y, med, z, v, residual, t, ns)
    for method, estimate, c in zip(('stable','stable_year','stable_window'),predicted,b):
        base = (c[22:32]@q + c[42:48]@extra[:6])[ids]
        base += d*(c[32:37]@q[:5] + c[48:]@extra[6:])[ids]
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
    half = rule.prior.old.old.base.base.Z*np.sqrt(var+noise)*rule.WIDTH
    z = selected[:, :n]-y
    residual = (rule.prior.old.weight(y, med[:,None], v)*z).mean(1)
    estimates = predict(panel, window, ids, y, med, z, v, residual, t, ns)
    return {m: np.stack([c-frame.mean(), half]) for m,c in estimates.items()}


def scores(bank, panel, sample, target, stop, mask):
    # Use the scorer's reserved reference name separately within each matched pair.
    for control, method in rule.PAIRS:
        pair = {'adjusted':bank[control], method:bank[method]}
        for row in prev.scores(pair, panel, sample, target, stop, mask):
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
                bills.extend(dict(ref, method=name) for name in ('joint', 'stable'))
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
