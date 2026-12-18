"""Reconstruct the centers, deletion fits and source-only control radii."""
import argparse
from math import ceil, sqrt
import numpy as np

import paired48_audit as audit
import paired48_blend as blend
from paired48_followup import draw
from resilient48_dev import collect, WINDOWS, EXTRA, old
from resilient48_method import PANELS, PREFIX, OUT, models
from resilient48_fit import source_cells, transfer, control, shared

OMITS = ('none',*sorted(WINDOWS))


def write(name,rows):
    OUT.mkdir(exist_ok=True)
    (OUT/(name+'.csv')).write_bytes(audit.previous.taltech.csv_bytes(rows))


def historical():
    for year in PANELS:
        b,c = draw(year,audit.fit.prev.SEEDS['fresh']*100,audit.ORDINARY)
        for w in WINDOWS:
            yield from audit.batches(year,w,b,c,False)
    for p,w,b,c in audit.rare_draws(audit.RARE):
        yield from audit.batches(p,w,b,c,True)


def fits(stats):
    params = {'shared':{str(t):shared(stats,t)[1:].round(11).tolist() for t in PREFIX}}
    sensitivity = []
    for p in PANELS:
        other, = [q for q in PANELS if p!=q]
        dst = source_cells(stats,other,'none')
        params[p] = {}
        for omit in OMITS:
            src = source_cells(stats,p,omit)
            bank = dict(blend_transfer=control(src),regularized=transfer(src),
                        unpenalized=transfer(src,0.))
            params[p][omit] = {k:b[1:].round(11).tolist() for k,b in bank.items() if k!='unpenalized'}
            for k,b in bank.items():
                def metrics(v):
                    return abs(v[:,1]@b).mean(),np.sqrt(b@v@b).mean()
                i,j = metrics(src)
                u,v = metrics(dst)
                sensitivity.append(dict(training=p,omitted=omit,method=k,cells=len(src),
                                        skew=b[62],train_bias=i,train_rmse=j,eval_bias=u,
                                        eval_rmse=v,gap_bias=abs(i-u),gap_rmse=abs(j-v)))
    return params,sensitivity


def calibration(params,blocks):
    for name,t,a,tail in blocks:
        p = name[:7]
        n = PREFIX[t]
        active = [o for o in OMITS if o!=name[8:]]
        b = np.array([params[p][o]['blend_transfer'] for o in active])
        ix = np.flatnonzero(b.any(0))
        err = np.abs(a[:,0]+b[:,ix]@a[:,1:97][:,ix].T)
        err -= blend.allowance(a[:,78]-a[:,79],a[:,62])
        groups = [(48,np.ones(len(a),bool))] if tail else old.study.old.strata(a[:,99])
        for stop,mask in groups:
            if not tail and t==.5 and stop==48:
                continue
            quantiles = np.quantile(err[:,mask],.96,axis=1)*sqrt(n/24)
            for omit,q in zip(active,quantiles,strict=True):
                yield dict(panel=name,target=t,stop=stop,training=p,omitted=omit,
                           trials=int(mask.sum()),normalized96=q)
            if name[8:] in EXTRA:
                break


def radii(params,rows):
    for p in PANELS:
        for o in OMITS:
            a = [r for r in rows if r['training']==p and r['omitted']==o]
            keys = {(r['panel'],r['target'],r['stop']) for r in a}
            expected = 88 if o=='none' else (84 if o in EXTRA else 68)
            if (len(keys)!=expected or len(a)!=expected
                    or any(name[:7]!=p or name[8:]==o for name,_,_ in keys)):
                raise ValueError('Contaminated or incomplete calibration.')
            q = max(r['normalized96'] for r in a)
            table = {str(t):ceil(200*q*sqrt(24/n))/200 for t,n in PREFIX.items()}
            if o=='none' and table!={str(t):x for t,x in blend.BASE[p].items()}:
                raise ValueError('Original calibration changed.')
            params[p][o]['radius'] = table


def verify(params):
    locked = models()
    for p in PANELS:
        for o in OMITS:
            a,b = params[p][o],locked[p][o]
            for m in ('regularized','blend_transfer'):
                np.testing.assert_allclose(a[m],b[m],rtol=1e-7,atol=1e-8)
            if a['radius']!=b['radius']:
                raise ValueError('Control radii changed.')
    for k,b in params['shared'].items():
        np.testing.assert_allclose(b,locked['shared'][k],rtol=1e-4,atol=5e-5)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    params,sensitivity = fits(collect(parser.parse_args().workers))
    rows = list(calibration(params,historical()))
    radii(params,rows)
    verify(params)
    write('calibration',rows)
    write('sensitivity',sensitivity)
