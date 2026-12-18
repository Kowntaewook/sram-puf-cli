"""Reproduce the final exploratory fit, without reading any rank48 evaluation draws."""
import argparse

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import rank48_method as rule
import resilient48_dev
from fold48_audit import fit, rare_draws
from rank48_report import groups, by_cell, prev
from switch48_study import assignments, draw, profiles, old, EXTRA

SIZE = 700


def pilot(keys):
    """Take the first historical assignments in each stratum, including exact rare draws."""
    rows = {}
    def add(panel,w,ids,cols,conditional):
        f,x,v,stops = assignments(panel,w,ids,cols)
        for t,ns in stops.items():
            if conditional and t!=.5:
                continue
            marks = {}
            for p,target,k in keys:
                if p!=panel+'_'+w or target!=t or conditional!=(t==.5 and k==48):
                    continue
                ix = np.arange(SIZE) if k=='all' else np.flatnonzero(ns<48 if k=='early' else ns==k)
                if not len(ix):
                    raise ValueError('Empty historical stratum.')
                marks[p,t,k] = np.resize(ix,SIZE)
            pick = np.unique(np.concatenate(list(marks.values())))
            med,a = profiles(panel,w,f,ids[pick],x[pick],v,t,ns[pick])
            mat = np.column_stack([med-f.mean(),a])
            for name,ix in marks.items():
                rows[name] = mat[np.searchsorted(pick,ix)]
    for panel in rule.PANELS:
        ids,cols = draw(panel,fit.prev.SEEDS['fresh']*100,100000)
        for w in (*old.WINDOWS,*EXTRA):
            add(panel,w,ids,cols,False)
    for panel,w,ids,cols in rare_draws(3000):
        add(panel,w,ids,cols,True)
    return np.stack([rows[k] for k in keys])


def population(keys,stats,data,names):
    """Opposite-year candidates first, then same-year candidates for gap penalties."""
    bank = by_cell(prev.read('complete'),'pooled')
    control = np.array([[bank['none',*k]['switch'][j] for j in ('bias_pp','rmse_pp')] for k in keys])
    gram = np.array([stats[k][:97,:97]/stats[k][1,1] for k in keys])
    x = data.transpose(2,0,1)[1:]
    year = np.array([p.startswith('XMC2015') for p,_,_ in keys])
    half = rule.radius(x,np.array([rule.PREFIX[t] for _,t,_ in keys])[:,None])
    def coefficients(reverse):
        return np.array([[[1.,*rule.models()['XMC2016' if f!=reverse else 'XMC2015']['none'][m]]
                           for m in rule.CONTROLS] for f in year])
    errors = [np.einsum('ijk,ilk->ilj',data,coefficients(r)) for r in (False,True)]
    blend,reg = np.concatenate(errors).transpose(1,0,2)
    change = blend-reg
    legal = abs(change)<=.2*np.tile(half,(2,1))
    score = np.tile(rule.previous.direction(x),(2,1))
    selected = (score*np.sign(change)>.30)&legal
    mass = change*(blend+reg)
    c = coefficients(True)[:,1]
    local_bias = (gram[:,1]*c).sum(1)
    local_mse = np.einsum('ij,ijk,ik->i',c,gram,c)
    bias = np.r_[control[:,0],local_bias+(change*selected).mean(1)[len(keys):]]
    mse = np.r_[control[:,1]**2,local_mse+(mass*selected).mean(1)[len(keys):]]
    def mask(g):
        return np.array([k in names[g] for k in keys])
    core = mask('core128')
    subsets = [mask(g) for g in ('total','remaining9','new29','prior91','loss56')]
    subsets.extend([year,~year,year&core,~year&core])
    groups = np.stack([np.r_[t,t*0] for t in subsets]+[np.r_[t*0,t] for t in subsets[-2:]]).astype(float)
    groups /= groups.sum(1)[:,None]
    return score,change,mass,legal,selected,bias,mse,groups


def design(data):
    # A freely fitted proposal. The deployed feature centers, scales and margin were
    # rounded or chosen separately in historical screening.
    x = np.stack([data[:,:,i+1] for i in rule.SCALE],-1)
    x = np.concatenate([x,x])
    z = ((x-x.mean((0,1)))/x.std((0,1))).reshape(-1,len(rule.SCALE))
    i,j = np.triu_indices(z.shape[1])
    return np.column_stack([np.ones(len(z)),z,np.clip(z[:,i]*z[:,j],-4,4)])

def solve(stats,data,keys,names):
    score,d,mass,legal,selected,bias,mse,h = population(keys,stats,data,names)
    basis = design(data)
    step,wrong = np.sign(d),np.sign(mass)
    weights = np.array([2,.22,.35,.45,.4,1.25,.35,.4,.2,.6,.1])
    units = np.array([1000,2600,25])
    def objective(y):
        q = (basis@y[:-1]).reshape(d.shape)+score
        p = expit((q*step-.30-y[-1])*6)*legal
        change = p-selected
        b = bias+(change*d).mean(1)
        rmse = np.sqrt(mse+(change*mass).mean(1))
        delta = np.column_stack([abs(b)-abs(bias),rmse-np.sqrt(mse),(change*wrong).mean(1)])
        loss = h@delta*units
        grad = weights[:,None]+np.maximum(loss,0)*4
        value = (loss*weights[:,None]+np.maximum(loss,0)**2*2).sum()
        # Penalize shifts that would enlarge either historical transfer gap.
        for i,j in ((9,8),(7,10)):
            excess = np.maximum(loss[i,:2]-loss[j,:2]+.25,0)
            value += 8*(excess**2).sum()
            grad[i,:2] += 16*excess
            grad[j,:2] -= 16*excess
        db,dr,da = (h.T@grad*units).T
        deriv = ((db*np.sign(b))[:,None]*d+(dr*.5/rmse)[:,None]*mass+da[:,None]*wrong)
        deriv *= (6/SIZE)*p*(1-p)
        g = np.r_[basis.T@(deriv*step).ravel(),-deriv.sum()]
        penalty = np.sqrt(y*y+.0004)
        return value+.5*(y@y)+.65*penalty.sum(),g+y+.65*y/penalty

    result = minimize(objective,np.zeros(basis.shape[1]+1),jac=True,method='L-BFGS-B',
                      bounds=[(None,None)]*basis.shape[1]+[(-.3,.7)],options=dict(maxiter=70))
    return result.x[:-1]


def verify(stats,data=None):
    names = groups()
    keys = sorted(names['total'],key=str)
    if data is None:
        data = pilot(keys)
    proposal = solve(stats,data,keys,names)
    z = list(rule.SCALE)
    products = {(i,j):w for i,j,w in rule.PRODUCTS}
    expected = [6,*(rule.LINEAR.get(i,0) for i in z),
                *(products.get((i,j),0) for n,i in enumerate(z) for j in z[n:])]
    np.testing.assert_array_equal(np.round(10*proposal),expected)
    print('Reproduced all',len(expected),'rounded coefficients including zeros.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    verify(resilient48_dev.collect(parser.parse_args().workers))
