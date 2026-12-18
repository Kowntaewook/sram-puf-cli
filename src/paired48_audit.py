"""Reconstruct historical fits and width calibration for paired48."""
import argparse
from math import ceil

import numpy as np

from fold48_audit import fit, assignments, rare_draws, ORDINARY, RARE
import fold48_study as previous
import paired48_fit as learn
import paired48_method as rule

from concurrent.futures import ProcessPoolExecutor


def batches(panel,w,boards,cols,tail):
    frame,x,v,stops = assignments(panel,w,boards,cols)
    for t,ns in stops.items():
        if tail and t!=.5:
            continue
        acc = []
        for j in range(0,len(ns),12500):
            part = slice(j,j+12500)
            med,a,h,iqr = previous.prev.design(frame,boards[part],x[part],v,panel,w,t,ns[part])
            acc.append(np.column_stack([med-frame.mean(),a,h,iqr,ns[part]]))
        yield panel+'_'+w,t,np.vstack(acc),tail


def score(name,t,a,tail,model):
    panel = name[:7]
    x = a[:,1:97]
    h,iqr,ns = a[:,97],a[:,98],a[:,99].astype(int)
    shift = x@model['shared'][str(t)]
    norm = abs(a[:,0]+shift)/(h*rule.guard.multiplier('guard_year',x.T,iqr,shift))
    if 'width' in model:
        norm = norm/(1+np.clip(x@model['width'],-.20,.25))
    # Only the corresponding training source supplies its own radius.
    raw = abs(a[:,0]+x@model[panel])
    residual = raw-rule.allowance(x.T)
    groups = [(48,slice(None))] if tail else fit.old.study.old.strata(ns)
    for k,m in groups:
        if not tail and k==48 and t==.5:
            continue
        yield dict(panel=name,target=t,stop=k,trials=len(raw[m]),
                   ratio95=np.quantile(norm[m],.95),
                   raw965=np.quantile(raw[m],.965),
                   residual965=np.quantile(residual[m],.965))
        if name[8:] in fit.prev.EXTRA:
            break


def primary(job):
    panel,w,model = job
    seed = fit.prev.SEEDS['fresh']*100
    if panel=='XMC2015':
        b,c,_ = fit.old.study.fit.draw15(seed,ORDINARY)
    else:
        b,c = fit.budget.draw(panel,seed,ORDINARY)
    return [r for args in batches(panel,w,b,c,False) for r in score(*args,model)]


def calibration(model,workers):
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [(p,w,model) for p in fit.old.PANELS for w in fit.WINDOWS]
        for block in pool.map(primary,jobs):
            rows.extend(block)
    for p,w,b,c in rare_draws(RARE):
        for args in batches(p,w,b,c,True):
            rows.extend(score(*args,model))
    return rows


def thresholds(rows):
    for panel in rule.PANELS:
        keys = [(r['panel'],r['target'],r['stop']) for r in rows if r['panel'].startswith(panel+'_')]
        if len(keys)!=88 or len(set(keys))!=88:
            raise ValueError('Expected 88 distinct cells per panel.')
    def margin(r):
        steps = 4 if r['trials']<6000 else (3 if r['trials']<20000 else 1)
        return (ceil(100*r['ratio95'])+steps)/100
    def half(panel,t):
        q = max(r['residual965'] for r in rows if r['panel'].startswith(panel+'_') and r['target']==t)
        return ceil(200*q)/200
    radius = {p:{str(t):half(p,t) for t in rule.PREFIX} for p in rule.PANELS}
    factors = {str(t):[max(margin(r) for r in rows if r['target']==t and r['stop'] in ('all','early',k))
                       for k in (24,36,48)] for t in rule.PREFIX}
    return dict(radius=radius,factors=factors)


def solve(stats,generate):
    params = learn.centers(stats)
    raw = generate(params)
    params['width'] = learn.width(stats,raw)
    rows = generate(params)
    params.update(thresholds(rows))
    for r,old in zip(rows,raw,strict=True):
        r['before95'] = old['ratio95']
    return params,rows


def verify(params):
    frozen = rule.models()
    if any(params[k]!=frozen[k] for k in ('radius','factors')):
        raise ValueError('Calibration changed.')
    for k in (*rule.PANELS,'width'):
        np.testing.assert_allclose(params[k],frozen[k],atol=1e-6,rtol=1e-6)
    for k,b in params['shared'].items():
        np.testing.assert_allclose(b,frozen['shared'][k],atol=5e-5,rtol=1e-4)


if __name__=='__main__':
    from paired48_study import verify as check, write
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    check()
    params,rows = solve(fit.collect(args.workers),lambda model: calibration(model,args.workers))
    verify(params)
    write('calibration',rows)
