"""Replay paired shared and year-excluded estimators on the same XMC allocations."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import guard48_study as prev
import fold48_method as rule
from fold48_method import guard
from moment48_study import scores as paired_scores, combine as merge
from guard48_study import assignments, boot, budget, EXTRA, old, rare, taltech, local, scale

SEEDS = dict(fresh=20291111, confirm=20291121)
TAIL = dict(fresh=20291131, confirm=20291141)
LOCK = {
    'src/fold48_method.py': '992071a81dde0c8b4daf901b0683cc46ed266d7ea1963c7a7ba6499f59cee993',
    'src/fold48_fit.py': '2671350cbc88f21f28907638f2e59dcd64f53c188588e61f61b49db829a35ba4',
    'src/fold48_audit.py': 'a948fcc2fdab86e42a20fb6d3cbf39edb34a86be9aa72f5dd2cc33f39dc62f9f',
    'src/fold48.json': '37a6860a78f8735b78359be3ccd95d82deb7ca1246c4b299ce9fd2aa05f9d52e',
    'src/guard48_study.py': '21d1eb9d4e076a56a9a6e66c1210d926fef7f2e9fae53181641125466eeab5ae',
    'src/guard48_report.py': 'a2c2fdc5a1401676f09f2e7d8044394d4128c6bbd8f8eacacd1ef4d610cfbb88',
    'validation/FOLD48_PLAN.md': '872afeea5ab5c55816160579ae387b37d40744f5394ba1e535c8a27cfaaf7d09',
    'results/guard48/ablation.csv': 'fc5198a716bab1fef1b7c980e47f37e21904d7ea014b6fa1966cd6b8f6eb6a5a',
    'results/bridge48/diagnosis.csv': 'b14727c1be4e2d8160c735ede2dd740f54fec26cab0f8e74785afc550a67cfef',
    'results/guard48/historical.csv': '43731210a484347fa1d2fb448eb9f3aaf07a567a141c1959a7851f150c0da511',
    'results/guard48/xmc.csv': '837c6d567c33a21879b9dd063432a7a551a942f3956df57d51b7b4f791ad3880',
    'results/guard48/extra.csv': '4ad199bca678aeb27571991d4d7137bf8f53080312fe617744de830b5766e30e',
    'results/guard48/diagnosis.csv': 'cc05e4411c3a6b195d4fbbaaa9adea1d29090f7c93cbb2e4bed14e0670a44e52',
    'results/guard48/summary.csv': 'a978247919d27fd78850a5a3f335ae83fb9a161904bd58eb0893dbcd0835fbdf',
}
GROUPS = (('guard_year','scale_year','local_year','trim_year','fold_year'),
          ('legacy_excluded','uniform_excluded','fold_excluded'))


def verify():
    prev.verify()
    for path, digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path, digest)


def write(name, rows):
    rule.OUT.mkdir(exist_ok=True, parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def intervals(panel, window, frame, boards, selected, variances, t, ns):
    # Bound the temporary feature matrix while keeping the original draw order.
    blocks = defaultdict(list)
    for start in range(0,len(ns),12500):
        part = slice(start,start+12500)
        result = evaluate(panel,window,frame,boards[part],selected[part],variances,t,ns[part])
        for name,values in result.items():
            blocks[name].append(values)
    return {name:np.concatenate(parts,axis=1) for name,parts in blocks.items()}


def evaluate(panel,window,frame,boards,selected,variances,t,ns):
    med,x,h,iqr = prev.design(frame,boards,selected,variances,panel,window,t,ns)
    n = rule.PREFIX[t]
    truth = frame.mean()
    bank = {}
    for name,model in (('scale_year',scale),('local_year',local),('trim_year',guard.old)):
        shift = x[:,:model.SIZE]@model.fallback()
        if model is local:
            factor = local.ADAPTIVE[name][n]*local.shape(name,x[:,5],iqr,x[:,16],shift)
        elif model is scale:
            factor = scale.FACTORS[name]
        else:
            factor = model.FACTORS[name][n]*model.multiplier(name,x.T,iqr,shift)
        bank[name] = np.stack((med+shift-truth,h*factor))
    for name,b,table in (('guard_year',guard.fallback(),guard.FACTORS['guard_year']),
                         ('fold_year',rule.models()['shared'][str(t)],rule.FACTORS)):
        shift = x@b
        factor = guard.multiplier('guard_year',x.T,iqr,shift)*np.take(table[t],ns//12-2)
        bank[name] = np.stack((med+shift-truth,h*factor))
    source, = [p for p in rule.PANELS if p!=panel]
    for name,variant in zip(GROUPS[1],('legacy','uniform','small'),strict=True):
        shift = x@rule.models()[source][variant]
        half = np.full(len(x),rule.RADII[source][variant][t])
        bank[name] = np.stack((med+shift-truth,half))
    return bank


def scores(bank,panel,sample,target,stop,mask):
    for names in GROUPS:
        reference,method = names[0],names[-1]
        group = {('adjusted' if k==reference else k):bank[k] for k in names}
        for r in paired_scores(group,panel,sample,target,stop,mask):
            if r['method']=='adjusted':
                r['method'] = reference
            name = r['method']
            e,h = bank[name][:,mask]
            other = bank[reference if name==method else method][1,mask]
            r.update(under=int((e < -h).sum()),over=int((e > h).sum()),
                     cross_hits=int(((abs(e)<=other)&(other>0)&np.isfinite(other)).sum()),
                     wider=int((h>bank[reference][1,mask]).sum()))
            yield r


def combine(rows,label='pooled'):
    groups = defaultdict(list)
    for row in rows:
        groups[row['panel'],row['target'],row['stop'],row['method']].append(row)
    result = []
    for parts in groups.values():
        r, = merge(parts,label)
        for k in ('under','over','cross_hits','wider'):
            r[k] = sum(p[k] for p in parts)
        r['cross_pct'] = 100*r['cross_hits']/r['trials']
        r['wider_pct'] = 100*r['wider']/r['trials']
        result.append(r)
    return result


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
                bills.extend(dict(ref, method=name) for name in ('guard_year','fold_year','fold_excluded'))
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
