"""Paired XMC replay, including complete refits when a source window is missing."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import fsum, sqrt
from statistics import NormalDist
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import paired48_study as study
from paired48_study import old, boot, budget, rare, EXTRA, assignments
from paired48_followup import draw
from paired48_blend import allowance
from resilient48_method import PANELS, PREFIX, models, previous, radius
from resilient48_dev import extended
from resilient48_audit import OMITS, write

SEEDS = dict(fresh=20300411,confirm=20300421)
TAIL = dict(fresh=20300431,confirm=20300441)
FAMILIES = (('blend_transfer','regularized'),('paired_year','joint_shared'))


def errors(panel,window,frame,boards,selected,variances,t,ns):
    """Generate both intervals on identical reservations. Columns 0 and 1 are center error and radius."""
    p, = [y for y in PANELS if y!=panel]
    params,ref = models(),previous.models()
    k = str(t)
    bank = np.empty((len(OMITS)+1,2,2,len(boards)))
    b = np.array([[params[p][o][m] for m in FAMILIES[0]] for o in OMITS])
    ix = np.flatnonzero(b.any(axis=(0,1)))
    base = np.array([params[p][o]['radius'][k] for o in OMITS])
    for j in range(0,len(boards),10000):
        s = slice(j,j+10000)
        med,x,h,iqr = study.prev.prev.design(frame,boards[s],selected[s],variances,panel,window,t,ns[s])
        e = med-frame.mean()
        bank[:-1,:,0,s] = e+b[:,:,ix]@x[:,ix].T
        bank[:-1,0,1,s] = base[:,None]+allowance(x[:,77]-x[:,78],x[:,61])
        bank[:-1,1,1,s] = radius(x.T,PREFIX[t])
        shift = x@ref['shared'][k]
        bank[-1,0,0,s] = e+shift
        bank[-1,1,0,s] = extended(np.column_stack((e,x)))@np.r_[1.,params['shared'][k]]
        scale = previous.multiplier(x.T,iqr,shift,ref['width'])
        bank[-1,:,1,s] = h*scale*np.take(ref['factors'][k],ns[s]//12-2)
    return bank


def scores(bank,name,t,stop,mask):
    # Sum paired moments within batches. Reuse the same full set of draws across omissions.
    for idx,pair in enumerate(bank):
        methods = FAMILIES[int(idx==len(OMITS))]
        omitted = OMITS[idx] if idx<len(OMITS) else 'none'
        for i,m in enumerate(methods):
            e,h = pair[i][:,mask]
            base,other = pair[0,0,mask],pair[1-i,1,mask]
            valid = np.isfinite(e)&np.isfinite(h)&(h>0)
            inside = valid&(abs(e)<=h)
            d = e-base
            sq = d*(e+base)
            ident = name,t,stop,m,omitted
            yield ident,(len(e),int(inside.sum()),int((~valid).sum()),int((abs(e)<=other).sum()),
                         e.sum(),e@e,2*h.sum(),d@d,sq@sq)


def invoices(panel,window,seed,sample,t,ns,cols):
    bills = old.costs(panel,window,seed,sample,t,ns,cols)
    ref = next(r for r in bills if r['method']=='balanced')
    union = budget.baseline(panel,cols[:1250],ns[:1250]).copy()
    union[:,:PREFIX[t]] |= np.bitwise_or.reduce(budget.TRIPLE_MASK)
    count,cycles,cost = old.invoice(panel,window,union)
    if (int(count.max())!=ref['peak'] or count.max()>48 or cost.mean()!=ref['cost']
            or cycles.mean()!=ref['cycles'] or budget.COUNT[union].sum(1).mean()!=ref['records']):
        raise ValueError('Acquisition costs changed.')
    yield from (r for r in bills if r['method'] in ('fixed46','balanced'))
    for pair in FAMILIES:
        for method in pair:
            yield dict(ref,method=method)


def batch(job):
    panel,sample,j = job
    seed = SEEDS[sample]*100+j
    boards,cols = draw(panel,seed,100000)
    rows,costs = [],[]
    for window in (old.WINDOWS if j<6 else EXTRA):
        f,x,v,stops = assignments(panel,window,boards,cols)
        for t,ns in stops.items():
            bank = errors(panel,window,f,boards,x,v,t,ns)
            for k,mask in old.study.old.strata(ns):
                if t==.5 and k==48:
                    continue
                rows.extend(scores(bank,panel+'_'+window,t,k,mask))
                if j>=6:
                    break
            if j<6:
                costs.extend(invoices(panel,window,seed,sample+'-'+str(j),t,ns,cols))
    return rows,costs


def tail(exe,panel,sample):
    seed = TAIL[sample]*10+old.PANELS.index(panel)
    result = subprocess.run([exe,str(seed),str(rare.COUNT+32)],input=rare.payload(panel),
                            stdout=subprocess.PIPE,check=True)
    records = np.frombuffer(result.stdout,dtype=rare.RECORD)
    lookup = np.full(512,-1,dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    rows,totals = [],[]
    for j,w in enumerate(old.WINDOWS):
        part = records[records['window']==j]
        boards,perms = part['ids'],part['perm']
        if (len(part)!=rare.COUNT+32 or np.any(np.diff(np.sort(boards,axis=1),axis=1)==0)
                or np.any(np.sort(perms,axis=1)!=np.arange(9))):
            raise ValueError('Invalid conditional allocation.')
        mask = budget.BITS[perms[:,boot.BLOCK]].sum(2)
        f,x,v,stops = assignments(panel,w,boards,np.tile(lookup[mask],(1,4)))
        ids = np.flatnonzero(stops[.5]==48)[:rare.COUNT]
        if len(ids)!=rare.COUNT:
            raise ValueError('Insufficient conditional draws.')
        bank = errors(panel,w,f,boards[ids],x[ids],v,.5,stops[.5][ids])
        rows.extend(scores(bank,panel+'_'+w,.5,48,np.ones(len(ids),bool)))
        totals.append(dict(panel=panel+'_'+w,sample=sample,proposed=int(part['attempt'][ids[-1]]),
                           retained=len(ids)))
    return rows,totals


def merge(records,sample):
    blocks = defaultdict(list)
    for key,values in records:
        blocks[key].append(values)
    data = {}
    for key,parts in blocks.items():
        name,t,stop,m,omit = key
        expected = (1 if t==.5 and stop==48 else 6)*(2 if sample=='pooled' else 1)
        if len(parts)!=expected:
            raise ValueError('Incomplete allocation batches.')
        n,hits,invalid,cross,*sums = [fsum(col) for col in zip(*parts,strict=True)]
        mu,mse,width,d2,q2 = [s/n for s in sums]
        family = 176 if omit=='none' else 1760
        z = NormalDist().inv_cdf(1-.05/family)
        p = hits/n
        low = (p+z*z/(2*n)-z*sqrt((p*(1-p)+z*z/(4*n))/n))/(1+z*z/n)
        data[key] = dict(sample=sample,panel=name,target=t,stop=stop,method=m,omitted=omit,
                         trials=int(n),hits=int(hits),invalid=int(invalid),cross_hits=int(cross),
                         bias_pp=mu,rmse_pp=sqrt(mse),width_pp=width,coverage_pct=100*p,
                         simultaneous_low_pct=100*low,delta_second_moment=d2,mse_second_moment=q2)
    if len(data)!=4224:
        raise ValueError('Missing cells.')
    for (name,t,stop,m,omit),r in data.items():
        family = next(f for f in FAMILIES if m in f)
        base = data[name,t,stop,family[0],omit]
        n = r['trials']
        d = r['bias_pp']-base['bias_pp']
        q = r['rmse_pp']**2-base['rmse_pp']**2
        r.update(bias_delta_pp=d,bias_delta_mcse_pp=sqrt(max(0.,r['delta_second_moment']-d*d)/(n-1)),
                 mse_delta=q,mse_delta_mcse=sqrt(max(0.,r['mse_second_moment']-q*q)/(n-1)))
        yield r


def run(workers):
    study.verify()
    streams = {s:[] for s in SEEDS}
    costs,totals = [],[]
    with TemporaryDirectory() as tmp, ProcessPoolExecutor(max_workers=workers) as pool:
        exe = rare.build(tmp)
        tails = [(s,pool.submit(tail,exe,p,s)) for p in PANELS for s in SEEDS]
        jobs = [(p,s,j) for j in range(12) for p in PANELS for s in SEEDS]
        for (_,s,_),(rows,bills) in zip(jobs,pool.map(batch,jobs),strict=True):
            streams[s].extend(rows)
            costs.extend(bills)
        for s,future in tails:
            rows,proposals = future.result()
            streams[s].extend(rows)
            totals.extend(proposals)
    data = [r for s in streams for r in merge(streams[s],s)]
    data.extend(merge(streams['fresh']+streams['confirm'],'pooled'))
    write('complete',[r for r in data if r['omitted']=='none'])
    write('deletion',[r for r in data if r['omitted']!='none'])
    write('cost',costs)
    write('proposals',totals)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args().workers)
