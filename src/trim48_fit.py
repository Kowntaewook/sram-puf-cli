"""Rebuild XMC development moments for bounded board deviations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import local48_study as reference
import scale48_fit as base
import trim48_method as rule
from moment48_fit import boot, budget, old, prev, rare, WINDOWS
from moment48_method import terms


def bounded(d):
    for limit in rule.LIMITS:
        clipped = d.clip(-limit,limit)
        yield clipped.mean(1)
        yield np.abs(clipped).mean(1)


def moments(panel, window, boards, cols, conditional=False):
    f, selected, variance, stops = prev.assignments(panel, window, boards, cols)
    if conditional:
        hit = np.flatnonzero(stops[.5] == 48)[:180000]
        if len(hit) != 180000:
            raise ValueError('Insufficient historical conditional assignments.')
        boards, selected = boards[hit], selected[hit]
        stops = {.5: stops[.5][hit]}
    result = {}
    for n in sorted({rule.PREFIX[t] for t in stops}):
        ids = boards[:, :n]
        y, v = f[ids], variance[ids]
        z = selected[:, :n]-y
        med = np.median(y, axis=1)
        r = (rule.prior.old.weight(y, med[:,None], v)*z).mean(1)
        args = base.columns(panel, window, ids, y, med, z, v, r)
        extra = list(bounded(y-med[:,None]))
        for t,k in stops.items():
            if n != rule.PREFIX[t]:
                continue
            rest = terms(k, t, *args[:12])
            x = np.stack(np.broadcast_arrays(med-f.mean(), *rest, *args[12:], *extra), axis=1)
            levels = (48,) if conditional else ((24,36,48) if window in old.WINDOWS else ('all',))
            for stop in levels:
                if not conditional and t == .5 and stop == 48:
                    continue
                obs = x if stop == 'all' else x[k == stop]
                result[panel+'_'+window,t,stop] = obs.T@obs
    return result


def historical(job):
    panel, j = job
    seed = prev.SEEDS['fresh']*100+j
    if panel == 'XMC2015':
        ids, cols, _ = old.study.fit.draw15(seed, 200000)
    else:
        ids, cols = budget.draw(panel, seed, 200000)
    return [moments(panel,w,ids,cols) for w in (prev.EXTRA if j == 6 else old.WINDOWS)]


def conditional(exe, panel):
    seed = prev.TAIL['fresh']*10+old.PANELS.index(panel)
    data = subprocess.run([exe, str(seed), '180032'], input=rare.payload(panel),
                          stdout=subprocess.PIPE, check=True)
    rows = np.frombuffer(data.stdout, dtype=rare.RECORD)
    lookup = np.full(512,-1,dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    result = []
    for j,w in enumerate(old.WINDOWS):
        part = rows[rows['window']==j]
        masks = budget.BITS[part['perm'][:,boot.BLOCK]].sum(2)
        result.append(moments(panel,w,part['ids'],np.tile(lookup[masks],(1,4)),True))
    return result


def collect(workers):
    reference.verify()
    stats = {}
    with ProcessPoolExecutor(max_workers=workers) as pool, TemporaryDirectory() as tmp:
        exe = rare.build(tmp)
        jobs = [pool.submit(conditional,exe,p) for p in old.PANELS]
        jobs += [pool.submit(historical,(p,j)) for j in range(7) for p in old.PANELS]
        for job in jobs:
            for block in job.result():
                for key, gram in block.items():
                    stats[key] = stats.get(key,0.)+gram
    return stats



def design(f,boards,selected,variance,panel,w,t,ns):
    n = rule.PREFIX[t]
    ids = boards[:,:n]
    y,v = f[ids],variance[ids]
    med = np.median(y,axis=1)
    z = selected[:,:n]-y
    r = (rule.prior.old.weight(y,med[:,None],v)*z).mean(1)
    a = base.columns(panel,w,ids,y,med,z,v,r)
    x = np.stack(np.broadcast_arrays(*terms(ns,t,*a[:12]),*a[12:],*bounded(y-med[:,None])),axis=1)
    noise = (y*(100-y)).mean(1)/(n*rule.prior.BITS)
    _,var = rule.prior.old.old.anchor(n,t,ns,med)
    half = rule.prior.old.old.base.base.Z*np.sqrt(var+noise)*.90*.55
    lo,hi = np.quantile(y,[.25,.75],axis=1)
    return med,x,half,hi-lo


def fit_center(stats,mse,ridge,omit=None):
    cells = np.stack([stats[k]/stats[k][1,1] for k in sorted(stats) if k[0][8:] != omit])
    q = cells.mean(0)
    a = cells[:,1]
    h = a.T@a/len(a)+mse*q+ridge*np.diag(q.diagonal())
    ix = [k for k in range(1,rule.SIZE+1) if k!=13]
    b = np.zeros(rule.SIZE+1)
    b[ix] = np.linalg.solve(h[np.ix_(ix,ix)],-h[ix,0])
    return b[1:].round(10).tolist()


def width_model(samples):
    """Penalized mean absolute error regression on standardized, observed predictors."""
    a = np.vstack([x for x,y in samples])
    y = np.hstack([y for x,y in samples])
    mean = a.mean(0)
    sd = a.std(0)+1e-8
    x = (a-mean)/sd
    x[:,0] = 1.
    h = x.T@x/len(y)
    h[1:,1:] += .005*np.eye(x.shape[1]-1)
    b = np.linalg.solve(h,x.T@y/len(y))
    b[1:] /= sd[1:]
    b[0] -= b[1:]@mean[1:]
    return b.round(10).tolist()


def learn_width(centers):
    samples = {m:[] for _,m in rule.PAIRS}
    seed = prev.SEEDS['fresh']*100+1
    for panel in old.PANELS:
        if panel=='XMC2015':
            boards,cols,_ = old.study.fit.draw15(seed,2500)
        else:
            boards,cols = budget.draw(panel,seed,2500)
        for w in WINDOWS:
            f,x,v,stops = prev.assignments(panel,w,boards,cols)
            for t,ns in stops.items():
                med,a,half,iqr = design(f,boards,x,v,panel,w,t,ns)
                for (_,method),key in zip(rule.PAIRS,('joint',None,w),strict=True):
                    shift = a@(centers[key] if key else rule.fallback())
                    fields = np.stack(rule.width_features(a.T,iqr,shift),axis=1)
                    samples[method].append((fields,abs(med+shift-f.mean())/half))
    return {m:width_model(s) for m,s in samples.items()}


def solve(stats):
    centers = {'joint':fit_center(stats,.00025,1e-10),
               **{w:rule.mix(rule.old.models()[w]) for w in WINDOWS}}
    return {**centers, 'width':learn_width(centers)}


def check(stats):
    actual = solve(stats)
    for name in ('joint',*WINDOWS):
        np.testing.assert_allclose(actual[name],rule.models()[name],atol=1e-7,rtol=1e-6)
    for _,method in rule.PAIRS:
        np.testing.assert_allclose(actual['width'][method],rule.models()['width'][method],atol=1e-7,rtol=1e-6)


def save(stats):
    rule.MODEL.write_text(json.dumps(solve(stats),indent=2)+'\n')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    stats = collect(args.workers)
    if args.check:
        check(stats)
    else:
        save(stats)
