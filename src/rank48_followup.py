"""Follow-up after the failed temporal check. Do not merge these results with the original test.

Use two fresh streams per panel on the same early window. Compare the two original
candidates, switch, rank, the always-shared center and the protected policy. Keep
the radius and measurement design fixed. Report the oracle ceiling for coverage
using only the original two candidates. For each earlier window certify whether
the gate can ever fire on any subset of the reserved size.
"""
from concurrent.futures import ProcessPoolExecutor
from math import fsum, sqrt
from statistics import NormalDist

import numpy as np

from center48_study import table
import rank48_guard as policy
from rank48_study import (base, draw, assignments, verify, write, PANELS, PREFIX, HOLDOUT,
                          OMITS, decisions, rule)

SEEDS = dict(fresh=20300711,confirm=20300721)
METHODS = (*rule.CONTROLS,'switch','rank','guard_shared','protected')


def support():
    """A full-frame count below half the smallest prefix rules out every activation."""
    for panel in PANELS:
        for w in [HOLDOUT,*[k for k in OMITS if k!='none']]:
            frame,_,v = table(panel,w)
            sd = np.sqrt(v)
            hits = int(policy.moderate(sd).sum())
            possible = policy.abstain(hits,min(PREFIX.values()))
            if w!=HOLDOUT and possible:
                raise ValueError('Replay the protected policy on the affected window.')
            yield dict(panel=panel+'_'+w,boards=len(frame),moderate_boards=hits,
                       smallest_prefix=min(PREFIX.values()),possible=int(possible),
                       median_sd_pp=float(np.median(sd)),mean_pp=float(frame.mean()),
                       median_pp=float(np.median(frame)))


def predictions(panel,b,c):
    f,x,v,stops = assignments(panel,HOLDOUT,b,c)
    source, = [p for p in PANELS if p!=panel]
    for t,ns in stops.items():
        n = PREFIX[t]
        # The shared center uses target and actual stop even at a common prefix.
        med,a = base.profiles(panel,HOLDOUT,f,b,x,v,t,ns)
        _,l,r,picks,h = next(decisions(a,t,source,['none'],False))
        before,rank = [np.where(m,l,r) for m in picks]
        shared = a@np.asarray(rule.guard.fallback())
        enabled = policy.abstain(policy.moderate(np.sqrt(v[b[:,:n]])).sum(axis=1),n)
        protected = np.where(enabled,shared,rank)
        centers = med+np.stack([l,r,before,rank,shared,protected])
        yield t,ns,centers,h,enabled,med,f,b


def batch(job):
    panel,sample,j = job
    ids,cols = draw(panel,SEEDS[sample]*100+j,100000)
    rows = []
    for t,ns,centers,h,flag,med,f,b in predictions(panel,ids,cols):
        # All centers, gates and radii are fixed before scoring against the frame.
        err = centers-f.mean()
        n = PREFIX[t]
        boards = np.maximum(n,ns)
        common = (len(ns),flag.sum(),(np.minimum(abs(err[0]),abs(err[1]))<=h).sum(),
                  (err[2]==err[3]).sum(),boards.sum(),(9*n+3*(boards-n)).sum(),
                  (2*h).sum(),(med-f.mean()).sum())
        for m,e in zip(METHODS,err,strict=True):
            valid = np.isfinite(e)&np.isfinite(h)&(h>0)
            rows.append((panel,sample,t,m,boards.max(),*common,(valid&(abs(e)<=h)).sum(),
                         (~valid).sum(),e.sum(),(e*e).sum()))
    return rows


def merge(data):
    z = NormalDist().inv_cdf(1-.05/8)
    for sample in (*SEEDS,'pooled'):
        for panel in PANELS:
            for t in PREFIX:
                for m in METHODS:
                    parts = [r for r in data if r[0]==panel and sample in (r[1],'pooled') and r[2:4]==(t,m)]
                    if len(parts)!=(12 if sample=='pooled' else 6):
                        raise ValueError('Incomplete temporal follow-up.')
                    peak = max(r[4] for r in parts)
                    (n,flag,oracle,same,boards,records,width,med,hits,invalid,bias,mse) = [
                        fsum(col) for col in zip(*(r[5:] for r in parts),strict=True)]
                    p = hits/n
                    low = (p+z*z/(2*n)-z*sqrt((p*(1-p)+z*z/(4*n))/n))/(1+z*z/n)
                    yield dict(sample=sample,panel=panel+'_'+HOLDOUT,target=t,stop='all',
                               method=m,trials=int(n),peak=int(peak),boards=boards/n,records=records/n,
                               gate_pct=100*flag/n,oracle_coverage_pct=100*oracle/n,
                               equal_centers_pct=100*same/n,median_bias_pp=med/n,bias_pp=bias/n,
                               rmse_pp=sqrt(mse/n),width_pp=width/n,hits=int(hits),invalid=int(invalid),
                               coverage_pct=100*p,simultaneous_low_pct=100*low)


if __name__=='__main__':
    verify()
    write('support',list(support()))
    jobs = [(p,s,j) for j in range(6) for p in PANELS for s in SEEDS]
    with ProcessPoolExecutor(max_workers=4) as pool:
        write('followup',list(merge([r for rows in pool.map(batch,jobs) for r in rows])))
