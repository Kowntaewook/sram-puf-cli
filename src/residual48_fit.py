"""Rebuild and audit the final exploratory correction using historical XMC draws only."""
import numpy as np
from scipy.optimize import minimize

import rank48_fit as pilot
import rank48_method as rank
import rank48_report as old
from residual48_method import TERMS, PANELS, PREFIX, models
from residual48_report import groups, by_cell

COLUMNS = [0,*rank.SCALE,4,5,7,8,14,16,23,24,25,27,29,30,31,62,66,67,68,69,70,71,
           72,73,75,76,79,80,81,82,84,85,86,87,88,89,90,91,92,93,94,95]


def moments(data,keys):
    """Compute the paired linear and quadratic terms once, across 22 source splits."""
    test = by_cell(old.read('complete')+old.read('deletion'),'pooled')
    train = by_cell(old.read('training'),'pooled')
    x = data.transpose(2,0,1)[1:]
    half = rank.radius(x,np.array([PREFIX[t] for p,t,k in keys])[:,None])
    score = rank.direction(x)
    errors,controls = [],[]
    for o in models()[PANELS[0]]:
        for reverse,bank in enumerate((test,train)):
            coef = np.array([[models()[PANELS[int(p[:7]==PANELS[0])^reverse]][o][m]
                              for m in rank.CONTROLS] for p,t,k in keys])
            blend,reg = np.einsum('kij,klj->lki',data[:,:,1:],coef)
            pick = rank.choose(blend-reg,score,half,coef[:,0,61,None])
            errors.append(data[:,:,0]+np.where(pick,blend,reg))
            controls.append([[bank[o,*k]['rank'][c] if (o,*k) in bank else 0.
                              for c in ('bias_pp','rmse_pp')] for k in keys])
    design = x[COLUMNS].transpose(1,2,0)
    loc = design.mean((0,1))
    sd = design.std((0,1))
    loc[0],sd[0] = 0.,1.
    design = np.clip((design-loc)/sd,-3,3)
    n = data.shape[1]
    quad = design.transpose(0,2,1)@design/n
    cross = (np.asarray(errors).transpose(1,0,2)@design/n).transpose(1,0,2)
    return np.asarray(controls),design.mean(1),cross,quad,loc,sd


def fit(data):
    names = groups()
    keys = sorted(names['total'],key=str)
    base,mean,cross,quad,loc,sd = moments(data,keys)
    # Match the column indexing order used in the exploratory subset search.
    ix = list(range(len(COLUMNS)))
    mean,cross,quad = mean[:,ix],np.ascontiguousarray(cross)[:,:,ix],quad[:,ix][:,:,ix]
    def mask(label):
        return np.array([k in names[label] for k in keys])
    cells = [mask(g) for g in ('loss4',*PANELS,'core128')]
    cells.extend([mask('remaining9')|mask('new29'),mask('prior91'),mask('other172'),mask('total')])
    g = np.array(cells).astype(float)
    g /= g.sum(1)[:,None]
    dif = np.zeros((2,10,2,176))
    for i,source in enumerate(PANELS):
        for j in range(10):
            train = mask(source)&mask('core128')&(base[2*j+3,:,1]!=0)
            dif[i,j,0,~mask(source)&mask('core128')] = -1/64
            dif[i,j,1,train] = 1/train.sum()
    # Work in thousandths of one percentage point. Predict the change from the
    # historical control by adding the paired pilot change in each moment.
    target = np.array([[-.09,-.17],[-.12,-.12]])*1.4
    weight = np.array([.08,.3,.2,.5,.22,.25,.2,.9])[:,None]*[1.,2.]
    def gap(y):
        return np.einsum('mijk,ijkp->mip',dif,y[2:].reshape(10,2,176,2))
    def objective(u):
        db = mean@u
        dm = 2*cross@u+.001*np.einsum('ijk,j,k->i',quad,u,u)
        b = base[:,:,0]*1000+db
        rmse = np.sqrt(np.maximum(1.,(base[:,:,1]*1000)**2+1000*dm))
        val = np.stack([abs(b),rmse],2)
        diff = val-abs(base)*1000
        ov = gap(val)
        gaps = (abs(ov)-abs(gap(abs(base)*1000))).mean(1)-target
        weights = np.zeros_like(diff)
        loss = 0.
        for i,s in enumerate((diff[0],diff[2::2].mean(0))):
            d = g@s
            z = g.T@(weight+2*np.maximum(d+.08,0))
            p = np.maximum(s,0)
            joint = np.maximum(np.minimum(s[:,0],s[:,1]),0)
            loss += (d*weight+np.maximum(d+.08,0)**2).sum()+.25*(p*p).mean()+500*(joint**2).mean()
            z += .5*p/p.size
            z[np.arange(176),s.argmin(1)] += 1000*joint/176
            if i:
                weights[2::2] = z/10
            else:
                weights[0] = z
        excess = np.maximum(gaps,0)
        loss += 22*(excess*excess).sum()
        weights[2:] += np.einsum('mijk,mip->ijkp',dif,np.sign(ov)*excess[:,None,:]*4.4).reshape(20,176,2)
        grad = (weights[:,:,0]*np.sign(b)).sum(0)@mean
        grad += np.einsum('ki,kij->j',weights[:,:,1]*1000/rmse,cross+.001*quad@u)
        return loss+.18*.035*(u@u),grad+.07*.18*u
    result = minimize(objective,np.zeros(len(COLUMNS)),jac=True,method='L-BFGS-B',options=dict(maxiter=150))
    return [(i,l,s,w) for i,l,s,w in zip(COLUMNS,loc,sd,result.x.round(2),strict=True) if w]


if __name__=='__main__':
    pilot.SIZE = 2500
    result = fit(pilot.pilot(sorted(groups()['total'],key=str)))
    np.testing.assert_allclose(result,TERMS,rtol=0.,atol=1e-10)
    print('Historical residual terms reproduced',len(result))
