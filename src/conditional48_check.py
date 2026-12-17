"""Separate precision check of the borderline XMC 36-board stratum."""
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import sys

import numpy as np

import conditional48_study as study
import conditional48_method as rule
import conditional48_fit as fit
import budget48_study as b

START = dict(extra1=2027101100,extra2=2027102100)


def batch(seed,count=100000):
    p = 'XMC2016'
    truth = fit.pairs(p).mean()
    boards,cols = b.draw(p,seed,count)
    ns = b.stopping(p,boards,cols)
    x = fit.values(p)[boards,cols]
    estimate,_ = b.fixed(p,boards,seed,46,7,truth)
    ref = estimate('cf')[1:]
    out = []
    for panel,t in rule.FOCUS:
        if panel!=p:
            continue
        for n in (24,36):
            use = ns[t]==n
            if not use.any():
                continue
            y = study.signed(x[use,:n],truth,rule.calibration()[p,t,n])
            for m,(lo,hi) in [('conditional',y),('sensitivity',ref[:,use])]:
                out.append((t,n,m,len(lo),int(((lo<=0)&(hi>=0)).sum()),float((hi-lo).sum())))
    return out


def summarize(sample,chunks):
    groups = defaultdict(list)
    for chunk in chunks:
        for t,n,m,size,hits,width in chunk:
            for stop in (n,'early'):
                groups[t,stop,m].append((size,hits,width))
    for (t,n,m),group in groups.items():
        total,hits,width = map(sum,zip(*group))
        yield dict(sample=sample,panel='XMC2016',target=t,stop=n,method=m,trials=total,hits=hits,
                   **b.ci.coverage(hits,total),width_pp=width/total)


if __name__=='__main__':
    study.verify()
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 4) as pool:
        data = {name:list(pool.map(batch,range(first,first+20))) for name,first in START.items()}
    data['additional'] = data['extra1']+data['extra2']
    fit.write('precision',[row for sample,chunks in data.items() for row in summarize(sample,chunks)])
