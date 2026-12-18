"""Refit a shared XMC center and two source-specific estimators on historical moments."""
import numpy as np

import guard48_fit as previous
import guard48_method as guard
from trim48_fit import old, WINDOWS

# Indices include the leading median error, so the intercept is 1.
SMALL = (1,17,62,89,90)


def moments(stats):
    return np.stack([stats[k]/stats[k][1,1] for k in sorted(stats)])


def source_fit(stats,source,variant):
    """Fit only the specified panel. The legacy pilot is used only for the historical control."""
    if source not in old.PANELS:
        raise ValueError('Specify the training panel.')
    subset = {k:v for k,v in stats.items() if k[0].startswith(source+'_')}
    if len(subset)!=64:
        raise ValueError('Expected 64 development cells for the source panel.')
    if variant in ('legacy','uniform'):
        return previous.center(subset,weighted=variant=='legacy')
    if variant!='small':
        raise ValueError('Unknown source estimator.')
    cells = moments(subset)
    b = previous.refit(cells,SMALL,.3,.001,np.ones(len(cells)))
    return b[1:].round(10).tolist()


def shared(stats,target=None,protect=True,updates=10):
    """Fit across years, increasing MSE weights where relative RMSE is high."""
    cells = moments({k:v for k,v in stats.items() if target is None or k[1]==target})
    a = cells[:,1]
    b = np.r_[1.,guard.fallback()]
    x = abs(a@np.r_[1.,guard.old.fallback()])
    y = abs(a@b)
    def normalize(z):
        return z/z.mean()
    def weights(z):
        return normalize((z*z+.0002**2)**(-.65))
    w = .5*(weights(x)+weights(y))
    if protect:
        w *= 1+np.clip(10*(y-x)/(x+.0002),0,3)
    bias = (a.T*normalize(w))@a/len(a)
    ridge = 1e-7*np.diag(cells.mean(0).diagonal())
    ref = np.sqrt(b@cells@b)
    mse = .003 if target is None else .006
    risk = np.ones(len(a))
    ix = previous.KEEP
    for _ in range(updates):
        h = bias+ridge+mse*np.average(cells,weights=risk,axis=0)
        c = np.zeros(len(b))
        c[0] = 1.
        c[ix] = np.linalg.solve(h[np.ix_(ix,ix)],-h[ix,0])
        risk = normalize(risk*np.exp(5*(np.sqrt(c@cells@c)/ref-1)))
    return c[1:]


def blend(stats,**kwargs):
    common = shared(stats,**kwargs)
    return {str(t):(.7*common+.3*shared(stats,t,**kwargs)).round(10).tolist()
            for t in guard.PREFIX}


def solve(stats):
    return dict(shared=blend(stats),
                **{p:{m:source_fit(stats,p,m) for m in ('legacy','uniform','small')}
                   for p in old.PANELS})
