"""Matched XMC replay with identical allocations and crossed center/width checks."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import scale48_study as prev
import scale48_fit as fit
import scale48_method as scale
import local48_method as rule
from moment48_study import scores as paired_scores
from scale48_study import assignments, boot, budget, EXTRA, old, rare, taltech

SEEDS = dict(fresh=20290811, confirm=20290821)
TAIL = dict(fresh=20290831, confirm=20290841)
LOCK = {
    'src/local48_method.py': 'b2421a35935905a44dac0a7a6006df6b0987e1ce004c5a4699f06eb1d1abfc87',
    'src/local48_fit.py': 'a49c79e9f0505d5eab384037c9cd317eccd8c8bb22f98047b89b09f216f6b0f1',
    'src/local48_audit.py': '761e3d098cc5ee6e411f58e195b3c31aa47f5faf95ad523e3bd4f21a8364734b',
    'src/local48.json': '92e0f0a5710cdd7fa5f60c1d341037f0a1f38ea5b6e7e4bc5456132eae9a90cb',
    'src/scale48_study.py': '6a6ebd1915ce969aad08d48c1ef87bff71deff1dd1db5caa5f6efe2374df2105',
    'src/scale48_report.py': 'd94aebde0e74485946587a27cc7cf6fb05c7bfcb91f9567e59e7acc7f2c77fee',
    'validation/LOCAL48_PLAN.md': '54a26c7882e5b443b12bec4ecd22c7a38ab39df1b102e3ad7d09e845a8977cdb',
    'results/scale48/xmc.csv': '6f3bf182cc2e6197caaf5516423cb23d38c27763bf19abe79c4476ebe95ffc46',
    'results/scale48/extra.csv': '78453832d0f9091f7dc24ae293b3a28b4ce1641f5390404e0bdc209e268b588a',
    'results/scale48/diagnosis.csv': 'ea45b3f4fb8e15722a11475fbe44ca7bf01e1a6aca15a0376c376692f4944081',
    'results/scale48/summary.csv': '304effbddd7e49279beab95ff7eee12b733626c4ac9a067309cb8187c95c4cbf',
}


def verify():
    prev.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def predict(panel, window, ids, y, med, z, v, residual, t, ns):
    terms = scale.old.old.old.old.terms(ns,t,*fit.base.base.base.base.components(y,med,z,v,residual))
    q = fit.base.base.base.base.profile(panel, window)
    extra = fit.base.base.base.profile(panel, window)
    shape = fit.base.base.profile(panel, window)
    pairs = fit.base.profile(panel, window)
    tails = fit.profile(panel, window)
    d = y-med[:,None]
    names = ('joint',panel,window)
    vectors = {prefix+suffix:mod.models()[key]
               for prefix,mod in (('narrow',scale.old.old), ('bridge',scale.old), ('scale',scale))
               for suffix,key in zip(('', '_year', '_window'),names,strict=True)}
    vectors.update(local=rule.models()['joint'], local_year=rule.fallback(),
                   local_window=rule.models()[window])
    b = np.array([v+[0.]*(rule.SIZE-len(v)) for v in vectors.values()])
    out = {}
    predicted = b[:,:22]@np.stack(np.broadcast_arrays(*terms))
    for method,estimate,c in zip(vectors,predicted,b,strict=True):
        base = (c[22:32]@q + c[42:48]@extra[:6] + c[61:72]@shape
                + c[72:77]@pairs + c[77:]@tails)[ids]
        base += d*(c[32:37]@q[:5] + c[48:61]@extra[6:])[ids]
        base += z*(c[37:42]@q[:5])[ids]
        out[method] = med+estimate+base.mean(1)
    return out, terms


def inputs(panel, window, frame, boards, selected, variances, t, ns):
    n = rule.PREFIX[t]
    ids = boards[:, :n]
    y, v = frame[ids], variances[ids]
    med = np.median(y, axis=1)
    noise = (y*(100-y)).mean(1)/(n*rule.prior.BITS)
    _, var = rule.prior.old.old.anchor(n, t, ns, med)
    half = rule.prior.old.old.base.base.Z*np.sqrt(var+noise)*scale.old.old.old.WIDTH*scale.old.old.FACTOR
    z = selected[:, :n]-y
    residual = (rule.prior.old.weight(y, med[:,None], v)*z).mean(1)
    estimates, terms = predict(panel, window, ids, y, med, z, v, residual, t, ns)
    lower, upper = np.quantile(y, [.25,.75], axis=1)
    return estimates, terms, med, upper-lower, half

def intervals(panel, window, frame, boards, selected, variances, t, ns):
    estimates, terms, med, iqr, half = inputs(panel, window, frame, boards, selected, variances, t, ns)
    bank = {}
    for m,c in estimates.items():
        factor = scale.FACTORS.get(m,1.)
        if m in rule.ADAPTIVE:
            multiplier = rule.shape(m,terms[5],iqr,terms[16],c-med)
            factor = rule.ADAPTIVE[m][rule.PREFIX[t]]*multiplier
        bank[m] = np.stack([c-frame.mean(),half*factor])
    return bank


def scores(bank, panel, sample, target, stop, mask):
    for (control,method) in rule.PAIRS:
        suffix = method[len('local'):]
        a,b = 'narrow'+suffix,'bridge'+suffix
        group = {'adjusted':bank[control],a:bank[a],b:bank[b],method:bank[method]}
        for row in paired_scores(group, panel, sample, target, stop, mask):
            if row['method']=='adjusted':
                row['method'] = control
            name = row['method']
            e = bank[name][0,mask]
            other = bank[control if name==method else method][1,mask]
            valid = (other > 0) & np.isfinite(other) & np.isfinite(e)
            row['cross_hits'] = int((valid & (abs(e)<=other)).sum())
            uniform = bank[b][1,mask]*rule.UNIFORM[method]
            valid = (uniform > 0) & np.isfinite(uniform) & np.isfinite(e)
            row['wider'] = int((bank[name][1,mask]>bank[control][1,mask]).sum())
            row['uniform_hits'] = int((valid & (abs(e)<=uniform)).sum())
            row['uniform_width_pp'] = 2*uniform.mean()
            yield row


def combine(rows,label='pooled'):
    def key(r):
        return r['panel'],r['target'],r['stop'],r['method']
    groups = defaultdict(list)
    for row in rows:
        groups[key(row)].append(row)
    merged = prev.combine(rows,label)
    for row in merged:
        block = groups[key(row)]
        row['wider'] = sum(r['wider'] for r in block)
        row['wider_pct'] = 100*row['wider']/row['trials']
        row['uniform_hits'] = sum(r['uniform_hits'] for r in block)
        row['uniform_pct'] = 100*row['uniform_hits']/row['trials']
        row['uniform_width_pp'] = sum(r['trials']*r['uniform_width_pp'] for r in block)/row['trials']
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
                bills.extend(dict(ref, method=name) for name in ('scale', 'local'))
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
