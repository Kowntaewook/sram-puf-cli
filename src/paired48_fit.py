"""Historical fits for XMC transfer and constrained shared estimation."""
import numpy as np

import fold48_fit as base
from fold48_method import models as previous, PANELS, PREFIX

# Column zero is the median error. The intercept is column one.
TRANSFER = (1,62,68,80,87,88,92)


def transfer(stats,source,terms=TRANSFER):
    if source not in PANELS:
        raise ValueError('Specify one training year.')
    subset = {k:v for k,v in stats.items() if k[0].startswith(source+'_')}
    if len(subset)!=64:
        raise ValueError('Expected 64 training cells.')
    v = base.moments(subset)
    return base.previous.refit(v,terms,.3,.0001,np.ones(len(v)))[1:].round(10).tolist()


def shared(stats,t,constrained=True):
    """Minimize a quadratic loss with 32 pairs of cellwise error limits."""
    from scipy.optimize import minimize
    v = base.moments({k:q for k,q in stats.items() if k[1]==t})
    if len(v)!=32:
        raise ValueError('Expected 32 training cells per target.')
    x = v[:,1]
    ref = np.r_[1.,previous()['shared'][str(t)]]
    delta = x@ref
    mse = ref@v@ref
    w = 1/(abs(delta)+.0003)
    w /= w.mean()
    q = (x.T*w)@x/len(x)+.015*v.mean(0)+1e-7*np.diag(v.mean(0).diagonal())
    # The median has unit weight. Preserve the old zero coefficient at position 13.
    ix = base.previous.KEEP
    transform = np.zeros((len(ref),len(ix)))
    transform[ix] = np.linalg.inv(np.linalg.cholesky(q[np.ix_(ix,ix)]).T)*.001
    gradient = ref@q@transform*1e6
    if not constrained:
        return (ref-transform@gradient)[1:].round(10).tolist()
    bias = x@transform
    linear = (ref@v)@transform
    quadratic = transform.T@v@transform
    limit = .98*abs(delta)
    scale = 1/(abs(delta)+.0003)

    def constraints(u):
        d = delta+bias@u
        return np.r_[(limit-d)*scale,(limit+d)*scale,
                     .998**2-1-((quadratic@u+2*linear)@u)/mse]

    def jacobian(u):
        return np.vstack([-scale[:,None]*bias,scale[:,None]*bias,
                          -2*(quadratic@u+linear)/mse[:,None]])

    result = minimize(lambda u:.5*u@u+gradient@u,np.zeros(len(ix)),method='SLSQP',
                      jac=lambda u:u+gradient,
                      constraints=dict(type='ineq',fun=constraints,jac=jacobian),
                      options=dict(ftol=1e-7,maxiter=250))
    if not result.success or constraints(result.x).min() < -1e-6:
        raise ValueError('Constrained center did not converge.')
    return (ref+transform@result.x)[1:].round(10).tolist()


def centers(stats):
    return dict(shared={str(t):shared(stats,t) for t in PREFIX},
                **{p:transfer(stats,p) for p in PANELS})


def width(stats,calibration):
    """Regress historical 95th percentile ratios on cell means with a variance penalty."""
    keys = sorted(stats)
    v = base.moments(stats)
    x = v[:,1,1:]
    vals = {(r['panel'],r['target'],r['stop']):r for r in calibration}
    levels = np.array([vals[k]['ratio95'] for k in keys])
    w = np.array([min(1,vals[k]['trials']/5000) for k in keys])
    q = np.average(v[:,1:,1:],axis=0,weights=w)
    gram = (x.T*w)@x/w.sum()
    h = .96*gram+.04*q+.0001*np.diag(q.diagonal())
    return np.linalg.solve(h,x.T@(w*(levels-1))/w.sum()).round(10).tolist()
