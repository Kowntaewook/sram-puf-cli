"""Matched XMC replay with identical allocations and crossed center/width checks."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import local48_study as prev
import trim48_fit as fit
import scale48_method as scale
import local48_method as local
import trim48_method as rule
from moment48_study import scores as paired_scores
from local48_study import assignments, boot, budget, EXTRA, old, rare, taltech

SEEDS = dict(fresh=20290911, confirm=20290921)
TAIL = dict(fresh=20290931, confirm=20290941)
LOCK = {
    'src/trim48_method.py': 'd130ed6486b58f39e87c22ff90ad297359d47cd7f8ee3d64fd5b68c9e928c4f0',
    'src/trim48_fit.py': '5254bb42fc655e7b112749bd3dd675c96b4095b5743de20be248bc1b4beb5b0d',
    'src/trim48_audit.py': 'ea15340bbeeb3868f00e44b1204a282b0632dc2e6155ecc5c9500a62d8e185be',
    'src/trim48.json': 'a825092d037eccf2dce6e816dc020b883d5914672fbe8ce24939dee2286f8b4b',
    'src/local48_study.py': 'fdd97ea46aac5b920b9a373434b9b6a0f26281581997910e07621b53384ac773',
    'src/local48_report.py': 'acc507b4ae4df345081b76e59cdbf42208633fc417c42fcb2cd104fa02dc6046',
    'validation/TRIM48_PLAN.md': '75817fad6d729e15dc175ea1ca05e0c5aee01f78fb66e48c22d34ac08929e034',
    'results/local48/xmc.csv': '22bd607d697430c481e085204272b5655c46a086f387b59898ab3fb93fc1f8f2',
    'results/local48/extra.csv': '554a94be481383dbbd86b6e3a326260bc9c8e23244f392cb4987a2b6b5018815',
    'results/local48/diagnosis.csv': 'cc76f592786acb2d686e776d26ecdb8a43ae6ced2a8da07c448c08b2e37636c5',
    'results/local48/summary.csv': '356ac10ef333782bdaf62f2e2b31f577d99ecafad4b35c2782de4b341bbcfa4f',
}


def verify():
    prev.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))



def intervals(panel, window, frame, boards, selected, variances, t, ns):
    med,x,half,iqr = fit.design(frame,boards,selected,variances,panel,window,t,ns)
    n = rule.PREFIX[t]
    bank = {}
    truth = frame.mean()
    for prefix,mod in (('narrow',scale.old.old),('scale',scale)):
        for suffix,key in zip(('', '_year','_window'),('joint',panel,window),strict=True):
            name = prefix+suffix
            shift = x[:,:mod.SIZE]@mod.models()[key]
            bank[name] = np.stack([med+shift-truth,half*scale.FACTORS.get(name,1.)])
    for (control,method),key in zip(rule.PAIRS,('joint',None,window),strict=True):
        old_b = local.models()[key] if key else local.fallback()
        shift = x[:,:local.SIZE]@old_b
        size = local.ADAPTIVE[control][n]*local.shape(control,x[:,5],iqr,x[:,16],shift)
        bank[control] = np.stack([med+shift-truth,half*size])
        b = rule.models()[key] if key else rule.fallback()
        shift = x@b
        factor = rule.multiplier(method,x.T,iqr,shift)*rule.FACTORS[method][n]
        bank[method] = np.stack([med+shift-truth,half*factor])
    return bank


def scores(bank, panel, sample, target, stop, mask):
    for (control,method) in rule.PAIRS:
        suffix = method[len('trim'):]
        a,b = 'narrow'+suffix,'scale'+suffix
        group = {'adjusted':bank[control],a:bank[a],b:bank[b],method:bank[method]}
        for row in paired_scores(group, panel, sample, target, stop, mask):
            if row['method']=='adjusted':
                row['method'] = control
            name = row['method']
            e = bank[name][0,mask]
            other = bank[control if name==method else method][1,mask]
            valid = (other > 0) & np.isfinite(other) & np.isfinite(e)
            row['cross_hits'] = int((valid & (abs(e)<=other)).sum())
            rescaled = bank[control][1,mask]*rule.BASELINE[method][rule.PREFIX[target]]
            valid = (rescaled > 0) & np.isfinite(rescaled) & np.isfinite(e)
            row['wider'] = int((bank[name][1,mask]>bank[control][1,mask]).sum())
            row['rescaled_hits'] = int((valid & (abs(e)<=rescaled)).sum())
            row['rescaled_width_pp'] = 2*rescaled.mean()
            yield row


def combine(rows,label='pooled'):
    def key(r):
        return r['panel'],r['target'],r['stop'],r['method']
    groups = defaultdict(list)
    for row in rows:
        groups[key(row)].append(row)
    merged = prev.prev.combine(rows,label)
    for row in merged:
        block = groups[key(row)]
        row['wider'] = sum(r['wider'] for r in block)
        row['wider_pct'] = 100*row['wider']/row['trials']
        row['rescaled_hits'] = sum(r['rescaled_hits'] for r in block)
        row['rescaled_pct'] = 100*row['rescaled_hits']/row['trials']
        row['rescaled_width_pp'] = sum(r['trials']*r['rescaled_width_pp'] for r in block)/row['trials']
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
                bills.extend(dict(ref, method=name) for name in ('local', 'trim'))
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
