"""Mechanism checks using the historical allocations only."""
import argparse
from math import comb, fsum

import numpy as np

import moment48_report as previous
import stable48_fit as fit
from stable48_study import rule, verify, write


def expected_median(frame, n):
    """Average of the two middle order statistics, sampled without replacement."""
    y = sorted(map(float,frame))
    h = n//2
    return fsum((y[i]+y[j])*.5*comb(i,h-1)*comb(len(y)-1-j,h-1)
                for i in range(h-1,len(y)-h)
                for j in range(i+1,len(y)-h+1))/comb(len(y),n)


def drift():
    bank = previous.cells(previous.read('xmc')+previous.read('extra'))
    for (name,t,stop), rows in bank.items():
        if stop != 'all':
            continue
        p, w = name[:7], name[8:]
        y, _, v = fit.prev.previous.table(p,w)
        gap = y.mean()-expected_median(y, rule.PREFIX[t])
        sd = expected_median(np.sqrt(v),rule.PREFIX[t])
        yield dict(panel=name, target=t, median_gap=gap, expected_typical_sd=sd,
                   **{m+'_bias': rows[m]['bias_pp'] for m,_ in rule.PAIRS},
                   **{m+'_shift': rows[m]['bias_pp']+gap for m,_ in rule.PAIRS})


def control(keys, moments, weights, omit, equal, drop):
    """Replay the old objective, holding total bias weight fixed within this fold."""
    use = [i for i,k in enumerate(keys) if omit not in (k[0][:7],k[0][8:])]
    q = moments[use,:43,:43]
    a = q[:,1]
    w = weights[use]
    if equal:
        w = np.full_like(w,w.mean())
    risk = q.mean(0)
    h = (a.T*w)@a/len(w) + .017*(risk+.0005*np.diag(risk.diagonal()))
    keep = [i for i in range(1,43) if not (drop and i==13)]
    b = np.zeros(rule.SIZE)
    b[np.array(keep)-1] = np.linalg.solve(h[np.ix_(keep,keep)],-h[keep,0])
    return b


def ablation(stats):
    keys = sorted(stats)
    x = np.stack([stats[k]/stats[k][1,1] for k in keys])
    ref = previous.cells(previous.prev.read('xmc'))
    weights = np.array([1. if k[-1]=='all' else
                        max(1.,.035/max(.0004,abs(ref[k]['adjusted']['bias_pp'])))**2
                        for k in keys])
    focus = {(r['panel'],r['target'],r['stop']) for r in previous.read('diagnosis')
             if r['abs_gain_pp'] < 0}
    for omit in ('joint', *fit.old.PANELS, *fit.WINDOWS):
        variants = {name:control(keys,x,weights,omit,equal,drop) for name,equal,drop in
                    [('old',False,False),('equal',True,False),('drop13',False,True),
                     ('both',True,True)]}
        np.testing.assert_allclose(variants['old'][:42],rule.old.models()[omit],
                                   rtol=1e-6,atol=1e-7)
        variants.update(unguarded=fit.train(stats,omit,False), stable=rule.models()[omit])
        split = 'full' if omit=='joint' else 'year' if omit in fit.old.PANELS else 'window'
        for k,q,weight in zip(keys,x,weights,strict=True):
            if omit not in ('joint',k[0][:7],k[0][8:]):
                continue
            row = dict(split=split, panel=k[0], target=k[1], stop=k[2], focus=int(k in focus),
                       weight=weight, share_pct=100*weight/weights.sum(),
                       coefficient13=variants['old'][12])
            for name,b in variants.items():
                coeff = np.r_[1.,b]
                row[name+'_bias'] = q[1]@coeff
                row[name+'_rmse'] = np.sqrt(coeff@q@coeff)
            yield row


def run(stats):
    for key, b in fit.solve(stats).items():
        np.testing.assert_allclose(b,rule.models()[key],rtol=1e-6,atol=1e-7)
    write('drift',list(drift()))
    write('ablation',list(ablation(stats)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    run(fit.collect(args.workers))
