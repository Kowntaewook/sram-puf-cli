"""Robust XMC transfer refits and a joint adjustment for overlapping stop groups."""
import numpy as np

from paired48_fit import TRANSFER, base
import paired48_method as prev
from resilient48_dev import WINDOWS, EXTRA
from resilient48_method import PANELS, PREFIX, FEATURES, PRODUCTS

BASIS = (*TRANSFER,79,84,75)


def source_cells(stats,source,omit):
    if source not in PANELS or omit not in ('none',*WINDOWS):
        raise ValueError('Unknown source or missing window.')
    cells = {k:v[:97,:97] for k,v in stats.items()
             if k[0].startswith(source+'_') and k[0][8:]!=omit
             and (isinstance(k[2],int) or k[0][8:] in EXTRA)}
    if {k[0][8:] for k in cells}!=set(WINDOWS)-{omit}:
        raise ValueError('Missing source window.')
    count = 64 if omit=='none' else (60 if omit in EXTRA else 52)
    if len(cells)!=count:
        raise ValueError('Missing source condition.')
    return base.moments(cells)


def transfer(v,penalty=.2):
    """Fit a single available year. Fix the skew prior before drawing validation data."""
    x = v[:,1]
    r = v.mean(0)
    q = x.T@x/len(v)+1.5*r+.0001*np.diag(r.diagonal())
    q[62,62] += penalty
    q[62,0] += .2*penalty

    def solve(ix):
        b = np.zeros(97)
        b[0] = 1.
        b[list(ix)] = np.linalg.solve(q[np.ix_(ix,ix)],-q[list(ix),0])
        return b
    return .5*(solve(BASIS)+solve((*BASIS,27)))


def control(v):
    def fit(terms,ridge):
        return base.previous.refit(v,terms,.3,ridge,np.ones(len(v)))
    return .25*fit(base.SMALL,.001)+.75*fit(TRANSFER,.0001)


def shared(stats,t,bb=.8,rr=.995,reg=.00001,include_aggregates=True):
    """Constrain the changes on stops, all draws and early draws separately."""
    from scipy.optimize import minimize
    selected = {k:m for k,m in stats.items() if k[1]==t and
                (include_aggregates or isinstance(k[2],int) or k[0][8:] in EXTRA)}
    if len(selected)!=(44 if include_aggregates else 32):
        raise ValueError('Incomplete shared development cells.')
    v = np.array([selected[k]/selected[k][1,1] for k in sorted(selected,key=str)])
    ref = np.r_[1.,prev.models()['shared'][str(t)],np.zeros(len(PRODUCTS))]
    ix = [1,*FEATURES,*range(97,len(ref))]
    x = v[:,1]
    delta = x@ref
    mse = ref@v@ref
    w = 1/(abs(delta)+.0003)
    w /= w.mean()
    q = (x.T*w)@x/len(x)+.04*v.mean(0)
    base_q = q[np.ix_(ix,ix)]+reg*np.diag(v.mean(0).diagonal()[ix])
    z = np.zeros((len(ref),len(ix)))
    z[ix] = np.linalg.inv(np.linalg.cholesky(base_q).T)*.001
    gradient = ref@q@z*1e6
    bias = x@z
    linear = (ref@v)@z
    quad = z.T@v@z
    limit = np.maximum(bb*abs(delta),.000005)
    scale = 1/(abs(delta)+.0003)

    def constraints(u):
        d = delta+bias@u
        return np.r_[(limit-d)*scale,(limit+d)*scale,rr**2-1-((quad@u+2*linear)@u)/mse]

    def jac(u):
        return np.vstack([-scale[:,None]*bias,scale[:,None]*bias,-2*(quad@u+linear)/mse[:,None]])

    result = minimize(lambda u:.5*u@u+gradient@u,np.zeros(len(ix)),method='SLSQP',
                      jac=lambda u:u+gradient,
                      constraints=dict(type='ineq',fun=constraints,jac=jac),
                      options=dict(ftol=1e-8,maxiter=250))
    if not result.success or constraints(result.x).min() < -1e-6:
        raise ValueError(f'Infeasible shared center for {t}.')
    return ref+z@result.x
