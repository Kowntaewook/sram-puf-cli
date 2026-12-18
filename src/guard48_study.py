"""Matched XMC replay with identical allocations and crossed center/width checks."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import moment48_fit as moment
import stable48_fit as stable
import narrow48_fit as narrow
import bridge48_fit as bridge
import scale48_fit as scale_fit
import trim48_study as prev
import guard48_fit as learn
import trim48_fit as fit
import scale48_method as scale
import local48_method as local
import guard48_method as rule
from moment48_study import scores as paired_scores
from local48_study import assignments, boot, budget, EXTRA, old, rare, taltech

SEEDS = dict(fresh=20291011, confirm=20291021)
TAIL = dict(fresh=20291031, confirm=20291041)
LOCK = {
    'src/guard48_method.py': 'da1d4cce8d159ef11c53f728aaf8499e107e67bd8d94d8384c887e12d34c5835',
    'src/guard48_fit.py': 'b92d6bf8e82137393de55dce65833f5c88c7392415299921728b94741d28d212',
    'src/guard48_audit.py': 'abfc1baf4c0a4f27b747218b3abe734bcc18c9d21ce3014d4b8d7954daff2f0d',
    'src/guard48.json': '093e2c45de8802cbe479f5b8610af73fd53bfc0f3dfc580a458dc4f066d5fa41',
    'src/trim48_study.py': 'fab6f2e32ba99bed22cde78e2d09978ea62145deeabd0ac079d4634959ee83d8',
    'src/trim48_report.py': 'f40d88ba4f0431090fcaa3838c21695e07c3122a13af28561303298b058cac2b',
    'validation/GUARD48_PLAN.md': 'b3cb684eb52cc1d6a6d9c3652eef7cf720066567f0f9d81b27a63de37a32633d',
    'results/bridge48/diagnosis.csv': 'b14727c1be4e2d8160c735ede2dd740f54fec26cab0f8e74785afc550a67cfef',
    'results/trim48/historical.csv': 'e0446cf9c04fc33f98b51c8b7a8e4bf90dc5e82f0018f5ddd4d27e72f658e60a',
    'results/trim48/xmc.csv': 'cb72353ab8ebd59949322edcbe4d08611a678e9273cfd02c6facf6cbd5e8692d',
    'results/trim48/extra.csv': '047935c49d5b24467b7a600b8ca26b7c3aaa62f85dabcbb911a99e8286993647',
    'results/trim48/diagnosis.csv': '4cc844abd20e23b272be82cbb303f13712abcccf1c448c11f408d7521634a18c',
    'results/trim48/summary.csv': '4906a568661b0419f21b8a5c969957e2d7bc415aeb7849ce8871c498148e0415',
}


def verify():
    prev.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def design(frame,boards,selected,variances,panel,window,t,ns):
    """Evaluate the historical design in small chunks using the unique board IDs."""
    n = rule.PREFIX[t]
    ids = boards[:,:n]
    y,v = frame[ids],variances[ids]
    med = np.median(y,axis=1)
    z = selected[:,:n]-y
    d = y-med[:,None]
    residual = (rule.prior.old.weight(y,med[:,None],v)*z).mean(1)
    start = fit.terms(ns,t,*moment.components(y,med,z,v,residual))
    x = np.empty((len(ns),rule.SIZE))
    x[:,:22] = np.stack(np.broadcast_arrays(*start),axis=1)
    # Each profile enters as a board mean or as a mean product with d or z.
    q = moment.profile(panel,window)
    r = stable.profile(panel,window)
    rows = np.arange(len(ns))[:,None]
    weights = np.zeros((len(ns),len(frame)))
    weights[rows,ids] = 1./n
    x[:,22:32] = weights@q.T
    x[:,42:48] = weights@r[:6].T
    x[:,61:84] = weights@np.vstack((narrow.profile(panel,window),
                                    bridge.profile(panel,window),scale_fit.profile(panel,window))).T
    weights[rows,ids] = d/n
    x[:,32:37] = weights@q[:5].T
    x[:,48:61] = weights@r[6:].T
    weights[rows,ids] = z/n
    x[:,37:42] = weights@q[:5].T
    x[:,84:] = np.stack(list(fit.bounded(d)),axis=1)
    noise = (y*(100-y)).mean(1)/(n*rule.prior.BITS)
    _,var = rule.prior.old.old.anchor(n,t,ns,med)
    half = rule.prior.old.old.base.base.Z*np.sqrt(var+noise)*.90*.55
    lo,hi = np.quantile(y,[.25,.75],axis=1)
    return med,x,half,hi-lo


def intervals(panel, window, frame, boards, selected, variances, t, ns):
    # Bound the temporary feature matrix while keeping the original draw order.
    blocks = defaultdict(list)
    for start in range(0,len(ns),12500):
        part = slice(start,start+12500)
        result = evaluate(panel,window,frame,boards[part],selected[part],variances,t,ns[part])
        for name,values in result.items():
            blocks[name].append(values)
    return {name:np.concatenate(parts,axis=1) for name,parts in blocks.items()}


def evaluate(panel, window, frame, boards, selected, variances, t, ns):
    med,x,half,iqr = design(frame,boards,selected,variances,panel,window,t,ns)
    n = rule.PREFIX[t]
    bank = {}
    truth = frame.mean()
    for prefix,mod in (('narrow',scale.old.old),('scale',scale)):
        for suffix,key in zip(('', '_year','_window'),('joint',panel,window),strict=True):
            name = prefix+suffix
            shift = x[:,:mod.SIZE]@mod.models()[key]
            bank[name] = np.stack([med+shift-truth,half*scale.FACTORS.get(name,1.)])
    for (control,method),key in zip(rule.old.PAIRS,('joint',None,window),strict=True):
        old_b = local.models()[key] if key else local.fallback()
        shift = x[:,:local.SIZE]@old_b
        size = local.ADAPTIVE[control][n]*local.shape(control,x[:,5],iqr,x[:,16],shift)
        bank[control] = np.stack([med+shift-truth,half*size])
        b = rule.old.models()[key] if key else rule.old.fallback()
        shift = x@b
        factor = rule.old.multiplier(method,x.T,iqr,shift)*rule.old.FACTORS[method][n]
        bank[method] = np.stack([med+shift-truth,half*factor])
    for (_,method),b in zip(rule.PAIRS,learn.vectors(rule.models(),window,t),strict=True):
        shift = x@b
        factor = rule.multiplier(method,x.T,iqr,shift)*np.take(rule.FACTORS[method][t],ns//12-2)
        bank[method] = np.stack([med+shift-truth,half*factor])
    return bank


def scores(bank, panel, sample, target, stop, mask, ns):
    for control,method in rule.PAIRS:
        suffix = method[len('guard'):]
        a,b = 'narrow'+suffix,'scale'+suffix
        group = {'adjusted':bank[control],a:bank[a],b:bank[b],method:bank[method],
                 'local'+suffix:bank['local'+suffix]}
        for row in paired_scores(group, panel, sample, target, stop, mask):
            if row['method']=='adjusted':
                row['method'] = control
            name = row['method']
            e = bank[name][0,mask]
            half = bank[name][1,mask]
            row['under'] = int((e < -half).sum())
            row['over'] = int((e > half).sum())
            other = bank[control if name==method else method][1,mask]
            valid = (other > 0) & np.isfinite(other) & np.isfinite(e)
            row['cross_hits'] = int((valid & (abs(e)<=other)).sum())
            rescaled = bank[control][1,mask]*np.take(rule.BASELINE[method][target],ns[mask]//12-2)
            valid = (rescaled > 0) & np.isfinite(rescaled) & np.isfinite(e)
            row['wider'] = int((bank[name][1,mask]>bank[control][1,mask]).sum())
            row['rescaled_hits'] = int((valid & (abs(e)<=rescaled)).sum())
            row['rescaled_width_pp'] = 2*rescaled.mean()
            yield row


def combine(rows,label='pooled'):
    def key(r):
        return r['panel'],r['target'],r['stop'],r['method']
    counts = defaultdict(lambda:[0,0])
    for row in rows:
        counts[key(row)][0] += row['under']
        counts[key(row)][1] += row['over']
    merged = prev.combine(rows,label)
    for row in merged:
        row['under'],row['over'] = counts[key(row)]
    return merged


def batch(job, size=100000):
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
                rows.extend(scores(bank, panel+'_'+block, j, t, stop, mask, ns))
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
                bills.extend(dict(ref, method=name) for name in ('trim', 'guard'))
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
        rows.extend(scores(bank, name, sample, .5, 48, np.ones(count, bool), stops[.5][ids]))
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
