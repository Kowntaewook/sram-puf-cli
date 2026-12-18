"""Rebuild the XMC predictors using only historical development assignments."""
import argparse
import json
import numpy as np

import guard48_method as rule
import trim48_fit as fit
from narrow48_audit import refit

KEEP = [i for i in range(1,rule.SIZE+1) if i!=13]


def center(stats,target=None,weighted=True):
    keys = [k for k in sorted(stats) if target is None or k[1]==target]
    cells = np.stack([stats[k]/stats[k][1,1] for k in keys])
    weights = np.ones(len(keys))
    if target is None:
        if weighted:
            error = cells[:,1]@np.r_[1.,rule.old.fallback()]
            weights = (error**2+.0002**2)**(-.6)
        mse,ridge = .005,1e-6
    else:
        mse,ridge = .0003,1e-9
    return refit(cells,KEEP,mse,ridge,weights)[1:].round(10).tolist()


def centers(stats):
    shared = center(stats)
    return dict(shared=shared, target={str(t):center(stats,t) for t in rule.PREFIX},
                **{w:rule.mix(rule.old.old.models()[w],shared) for w in fit.WINDOWS})


def vectors(model,w,t):
    return (model['target'][str(t)],model['shared'],model[w])


def width(samples):
    """Approximate a conditional 95th percentile by three cell-level residual updates."""
    a = np.vstack([x for x,y in samples])
    y = np.hstack([y for x,y in samples])
    avg,sd = a.mean(0), a.std(0)+1e-8
    x = (a-avg)/sd
    x[:,0] = 1.
    means = (np.stack([v.mean(0) for v,_ in samples])-avg)/sd
    means[:,0] = 1.
    gram = x.T@x/len(y)
    penalty = .002*np.eye(x.shape[1])
    penalty[0,0] = 0.
    b = 2.46*np.linalg.solve(gram+penalty,x.T@y/len(y))
    h = .5*gram+.5*means.T@means/len(means)+penalty
    cuts = np.cumsum([len(err) for _,err in samples])[:-1]
    for _ in range(3):
        residuals = np.split(y-x@b,cuts)
        q = np.array([np.quantile(res,.95) for res in residuals])
        b += np.linalg.solve(h,means.T@q/len(q))
    b[1:] /= sd[1:]
    b[0] -= b[1:]@avg[1:]
    return b.round(10).tolist()


def training(model):
    seed = fit.prev.SEEDS['fresh']*100+1
    for panel in fit.old.PANELS:
        if panel=='XMC2015':
            boards,cols,_ = fit.old.study.fit.draw15(seed,4000)
        else:
            boards,cols = fit.budget.draw(panel,seed,4000)
        for w in fit.WINDOWS:
            f,x,v,stops = fit.prev.assignments(panel,w,boards,cols)
            for t,ns in stops.items():
                med,a,half,iqr = fit.design(f,boards,x,v,panel,w,t,ns)
                strata = (ns==k for k in (24,36,48)) if w in fit.old.WINDOWS else [slice(None)]
                for mask in strata:
                    if len(ns[mask])<200:
                        continue
                    yield a[mask],iqr[mask],(med-f.mean())[mask],half[mask],vectors(model,w,t)


def solve(stats):
    model = centers(stats)
    samples = list(training(model))
    model['width'] = {}
    for index,(_,method) in enumerate(rule.PAIRS):
        group = []
        for a,iqr,err,h,v in samples:
            shift = a@v[index]
            fields = np.stack(rule.width_features(a.T,iqr,shift),axis=1)
            group.append((fields,abs(err+shift)/h))
        model['width'][method] = width(group)
    return model


def check(stats):
    actual = solve(stats)
    for key,ref in rule.models().items():
        if isinstance(ref,dict):
            for sub,b in ref.items():
                np.testing.assert_allclose(actual[key][sub],b,atol=1e-7,rtol=1e-6)
        else:
            np.testing.assert_allclose(actual[key],ref,atol=1e-7,rtol=1e-6)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--check',action='store_true')
    args = parser.parse_args()
    stats = fit.collect(args.workers)
    if args.check:
        check(stats)
    else:
        rule.MODEL.write_text(json.dumps(solve(stats),indent=2)+'\n')
