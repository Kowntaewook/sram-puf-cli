"""Separate weight, penalty, board-summary and training-count changes on historical draws."""
import argparse
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import narrow48_fit as fit
import narrow48_report as report
import tail48_report as tail
from narrow48_study import intervals, verify, write, rule


def refit(q, keep, mse, ridge, weight):
    a = q[:,1]
    risk = q.mean(0)
    h = (a.T*weight)@a/weight.sum() + mse*risk + ridge*np.diag(risk.diagonal())
    idx = list(keep)
    b = np.zeros(q.shape[-1])
    b[0] = 1.
    b[idx] = np.linalg.solve(h[np.ix_(idx,idx)],-h[idx,0])
    return b


def controls(keys, q):
    # Use 45k conditional draws at every intermediate step.
    earlier = report.cells(tail.read('xmc'))
    weights = np.array([1. if k[-1]=='all' else
                        max(1.,.035/max(.0004,abs(earlier[k]['adjusted']['bias_pp'])))**2
                        for k in keys])
    bounded = np.array([1. if k[-1]=='all' else 2. for k in keys])
    old_scale = .017/weights.mean()
    old_cols = list(range(1,43))
    base = [i for i in old_cols if i!=13]
    full = base+list(range(43,62))
    moments = list(range(62,66))
    tails = list(range(66,73))
    variants = {
        'joint': refit(q,old_cols,old_scale,old_scale*.0005,weights),
        'reweight': refit(q,old_cols,old_scale,old_scale*.0005,bounded),
        'penalty': refit(q,old_cols,.0065,.00002,bounded),
        'drop13': refit(q,base,.0065,.00002,bounded),
        'hinges': refit(q,base+list(range(43,49)),.0065,.00002,bounded),
        'stable': refit(q,full,.0065,.00002,bounded),
        'loss': refit(q,full,.001,.0000004,bounded),
        'moments': refit(q,full+moments,.001,.0000004,bounded),
        'tails': refit(q,full+tails,.001,.0000004,bounded),
        'shape45': refit(q,full+moments+tails,.001,.0000004,bounded),
    }
    for name, model in [('joint',rule.old.old), ('stable',rule.old)]:
        b = model.models()['joint']
        np.testing.assert_allclose(variants[name][1:len(b)+1],b,rtol=1e-6,atol=1e-7)
    return variants


def ablation(stats, original):
    keys = sorted(stats)
    short = np.stack([original[k]/original[k][1,1] for k in keys])
    long = np.stack([stats[k]/stats[k][1,1] for k in keys])
    variants = controls(keys,short)
    variants['narrow'] = np.r_[1.,rule.models()['joint']]
    focus = {(r['panel'],r['target'],r['stop']) for r in report.historical() if r['focus']}
    for k,q in zip(keys,long,strict=True):
        row = dict(panel=k[0],target=k[1],stop=k[2],focus=int(k in focus))
        for name,b in variants.items():
            row[name+'_bias'] = q[1]@b
            row[name+'_rmse'] = np.sqrt(b@q@b)
        yield row


def rare_draws(count):
    with TemporaryDirectory() as tmp:
        exe = fit.rare.build(tmp)
        lookup = np.full(512,-1,dtype=int)
        lookup[fit.budget.TRIPLE_MASK] = np.arange(84)
        for i,panel in enumerate(fit.old.PANELS):
            seed = fit.prev.TAIL['fresh']*10+i
            data = subprocess.run([exe,str(seed),str(count+32)],input=fit.rare.payload(panel),
                                  stdout=subprocess.PIPE,check=True)
            rows = np.frombuffer(data.stdout,dtype=fit.rare.RECORD)
            for j,w in enumerate(fit.old.WINDOWS):
                part = rows[rows['window']==j]
                masks = fit.budget.BITS[part['perm'][:,fit.boot.BLOCK]].sum(2)
                ids, cols = part['ids'], np.tile(lookup[masks],(1,4))
                f, x, v, ns = fit.prev.assignments(panel,w,ids,cols)
                hit = np.flatnonzero(ns[.5]==48)[:count]
                if len(hit)!=count:
                    raise ValueError('Missing original conditional draws.')
                yield panel,w,ids[hit],cols[hit]


def original_draws(stats):
    """Replace only the rare training moments by the original 45,000 accepted draws."""
    short = stats.copy()
    for panel,w,ids,cols in rare_draws(45000):
        f, x, v, ns = fit.prev.assignments(panel,w,ids,cols)
        n = rule.PREFIX[.5]
        boards = ids[:,:n]
        y = f[boards]
        med = np.median(y,1)
        z = x[:,:n]-y
        residual = (rule.prior.old.weight(y,med[:,None],v[boards])*z).mean(1)
        args = fit.columns(panel,w,boards,y,med,z,v[boards],residual)
        terms = rule.old.old.terms(ns[.5],.5,*args[:12])
        a = np.stack(np.broadcast_arrays(med-f.mean(),*terms,*args[12:]),1)
        short[panel+'_'+w,.5,48] = a.T@a
    return short


def development_ratios():
    """Replay the development subset used to check the proposed common factor."""
    for panel in fit.old.PANELS:
        seed = fit.prev.SEEDS['fresh']*100
        if panel == 'XMC2015':
            ids, cols, _ = fit.old.study.fit.draw15(seed,60000)
        else:
            ids, cols = fit.budget.draw(panel,seed,60000)
        for w in fit.WINDOWS:
            yield from ratios(panel,w,ids,cols,False)
    for panel,w,ids,cols in rare_draws(9000):
        yield from ratios(panel,w,ids,cols,True)


def ratios(panel, w, ids, cols, conditional):
    f,x,v,stops = fit.prev.assignments(panel,w,ids,cols)
    for t,ns in stops.items():
        if conditional and t!=.5:
            continue
        bank = intervals(panel,w,f,ids,x,v,t,ns)
        levels = (48,) if conditional else ((24,36,48) if w in fit.old.WINDOWS else ('all',))
        for stop in levels:
            if not conditional and t==.5 and stop==48:
                continue
            mask = ns>0 if stop=='all' else ns==stop
            for control,method in rule.PAIRS:
                ratio = np.abs(bank[method][0,mask])/bank[control][1,mask]
                yield dict(panel=panel+'_'+w,target=t,stop=stop,method=method,trials=len(ratio),
                           ratio95=float(np.quantile(ratio,.95)),factor=rule.FACTOR)


def run(stats, short):
    for name,b in fit.solve(stats).items():
        np.testing.assert_allclose(b,rule.models()[name],rtol=1e-6,atol=1e-7)
    write('ablation',list(ablation(stats,short)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    stats = fit.collect(args.workers)
    run(stats,original_draws(stats))
    write('calibration',list(development_ratios()))
