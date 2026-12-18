"""Paired XMC residual replay. Reuse the frozen decisions and matched invoices."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from math import fsum, sqrt
from statistics import NormalDist
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import residual48_method as rule
import residual48_refine as follow
import rank48_study as prev
from rank48_followup import support
from rank48_study import (PANELS, PREFIX, OMITS, EXTRA, old, boot, budget, draw, assignments,
                          rare, base, HOLDOUT, decisions)

SEEDS = dict(fresh=20300811,confirm=20300821)
TAIL = dict(fresh=20300831,confirm=20300841)
LOCK = {
    'src/residual48_method.py':'1961923a2688f0cb6602c1c8938c3903ab733d8b329fcc97cb2d3e52288122c3',
    'validation/RESIDUAL48_PLAN.md':'1135c6fded590d6dfb603e5a2931f3f95e68b9202d5843c9a8dd47159c1024fe',
    'src/rank48_guard.py':'238cec52bf76b809180823145d0504b552cb58f99ba6daf97d105da079c4ccca',
    'src/rank48_study.py':'f2bceb1ee1e8ff608c04f818eb256b5a107273b797eadeae169b3b70bf19d8e2',
    'src/rank48_report.py':'d62a868933143ff4ffbb85b6d7afdb8bed4fd4c6f449e400515cea9632962504',
    'src/rank48_followup.py':'3e8027d7d9f0cf89c86f1c45b19a5e575c09259c58318e413c30fd101b6e43ec',
    'results/rank48/complete.csv':'01493f4da30adba6b89b46f7b9ac65a9a4e69e174607ebbcaebbec958482ba22',
    'results/rank48/deletion.csv':'b45da7a90622987229b448e5c96251f847e06ce4c302bd61c1444ad04b04c034',
    'results/rank48/diagnosis.csv':'01a41b1cf20155bd209181de6c6a84daff1fcd038f1bbe2a98ab3a73f943a41d',
    'results/rank48/sensitivity.csv':'07ac72c04f8d510ab8b4e98ffd9c51c5b6792a87d9f803d7db7b9ea90f16c1c0',
    'results/rank48/training.csv':'fb347d3c12999eaecaab2ef1d0d2ec000dcd3309b27485e83ce4f673234ec51e',
}


def verify():
    prev.verify()
    for path,digest in LOCK.items():
        base.study.taltech.check_hash(boot.ROOT/path,digest)
    # This audit rules out the fallback for every original XMC reservation.
    list(support())
    if {i for i,*_ in rule.TERMS}&{1,2,3}:
        raise ValueError('Cannot share a target-dependent adjustment.')


def write(name,rows,folder=rule.OUT):
    folder.mkdir(exist_ok=True,parents=True)
    (folder/(name+'.csv')).write_bytes(base.study.taltech.csv_bytes(rows))


def values(before,after,half,training):
    for m,e in zip(rule.METHODS,(before,after),strict=True):
        fields = [e,e*e]
        if not training:
            valid = np.isfinite(e)&np.isfinite(half)&(half>0)
            delta = e-before
            fields.extend([2*half,valid&(abs(e)<=half),~valid,delta*delta,(delta*(e+before))**2])
        yield m,fields


def records(panel,window,f,boards,v,med,x,stops,conditional,refined=False):
    t = next(iter(stops))
    opposite, = [p for p in PANELS if p!=panel]
    first = window==HOLDOUT
    if first:
        n = PREFIX[t]
        enabled = rule.baseline.abstain(rule.baseline.moderate(np.sqrt(v[boards[:,:n]])).sum(1),n)
        fallback = x@np.asarray(rule.guard.fallback())
    shared = []
    if conditional:
        shared.append(([.5],48,None))
    else:
        shared.append((list(stops),'all',None))
        if window in old.WINDOWS:
            for target,ns in stops.items():
                for k,mask in old.study.old.strata(ns):
                    if k!='all' and (target,k)!=(.5,48):
                        shared.append(([target],k,np.flatnonzero(mask)))
    radius = rule.baseline.rank.radius(x.T,PREFIX[t])
    change = rule.correction(x.T,radius)
    if refined:
        change = follow.scale(change,radius)
    for source in ([opposite] if first else [opposite,panel]):
        training = source==panel
        omits = ['none'] if first else [o for o in OMITS if not training or o!=window]
        for o,blend,reg,picks,half in decisions(x,t,source,omits,False):
            shift = np.where(picks[1],blend,reg)
            before = np.where(enabled,fallback,shift) if first else shift
            after = np.where(enabled,fallback,shift+change) if first else shift+change
            err = med-f.mean()
            for m,fields in values(err+before,err+after,half,training):
                for targets,k,mask in shared:
                    if training and window not in EXTRA and k in ('all','early'):
                        continue
                    if mask is None:
                        row = (len(med),*(v.sum() for v in fields))
                    else:
                        row = (len(mask),*(v[mask].sum() for v in fields))
                    for target in targets:
                        yield (panel+'_'+window,target,k,m,o,source),row


def scores(panel,w,f,boards,x,v,stops,conditional=False,refined=False):
    # The shared center uses the target and actual stop. Only ordinary profiles can share.
    subsets = [{t:ns} for t,ns in stops.items()] if w==HOLDOUT else [
        {t:ns for t,ns in stops.items() if PREFIX[t]==n} for n in sorted({PREFIX[t] for t in stops})]
    for subset in subsets:
        t = next(iter(subset))
        med,features = base.profiles(panel,w,f,boards,x,v,t,subset[t])
        yield from records(panel,w,f,boards,v,med,features,subset,conditional,refined)


def batch(job):
    panel,sample,j,refined = job
    seed = (follow.SEEDS if refined else SEEDS)[sample]*100+j
    boards,cols = draw(panel,seed,100000)
    rows,costs = [],[]
    for window in (old.WINDOWS if j<6 else (*EXTRA,HOLDOUT)):
        f,x,v,stops = assignments(panel,window,boards,cols)
        rows.extend(scores(panel,window,f,boards,x,v,stops,refined=refined))
        if j<6:
            for t,ns in stops.items():
                bills = list(base.invoices(panel,window,seed,sample+'-'+str(j),t,ns,cols))
                costs.extend(r for r in bills if r['method'] in ('fixed46','balanced'))
                ref = next(r for r in bills if r['method']=='switch')
                costs.extend(dict(ref,method=m) for m in rule.METHODS)
    return rows,costs


def tail(exe,panel,sample,refined):
    seed = (follow.TAIL if refined else TAIL)[sample]*10+old.PANELS.index(panel)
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
        rows.extend(scores(panel,w,f,boards[ids],x[ids],v,{.5:stops[.5][ids]},True,refined))
        totals.append(dict(panel=panel+'_'+w,sample=sample,proposed=int(part['attempt'][ids[-1]]),
                           retained=len(ids)))
    return rows,totals


def merge(records,sample):
    blocks = defaultdict(list)
    for key,values in records:
        blocks[key].append(values)
    for (name,t,stop,m,omit,source),parts in blocks.items():
        expected = (1 if t==.5 and stop==48 else 6)*(2 if sample=='pooled' else 1)
        if len(parts)!=expected:
            raise ValueError('Incomplete allocation batches.')
        n,total,squares,*other = [fsum(col) for col in zip(*parts,strict=True)]
        row = dict(sample=sample,panel=name,target=t,stop=stop,method=m,omitted=omit,
                   training=source,trials=int(n),bias_pp=total/n,rmse_pp=sqrt(squares/n))
        if name[:7]!=source:
            width,hits,invalid,d2,q2 = other
            family = 8 if name[8:]==HOLDOUT else (176 if omit=='none' else 1760)
            row.update(hits=int(hits),invalid=int(invalid),width_pp=width/n,
                       coverage_pct=100*hits/n,simultaneous_low_pct=lower(hits,n,family),
                       diff_second=d2/n,mse_diff_second=q2/n)
        yield row


def lower(hits,n,family):
    z = NormalDist().inv_cdf(1-.05/family)
    p = hits/n
    return 100*(p+z*z/(2*n)-z*sqrt((p*(1-p)+z*z/(4*n))/n))/(1+z*z/n)


def run(workers,refined=False):
    save = partial(write,folder=rule.OUT/'refined' if refined else rule.OUT)
    verify()
    streams = {s:[] for s in SEEDS}
    costs,totals = [],[]
    with TemporaryDirectory() as tmp, ProcessPoolExecutor(max_workers=workers) as pool:
        exe = rare.build(tmp)
        tails = [(s,pool.submit(tail,exe,p,s,refined)) for p in PANELS for s in SEEDS]
        jobs = [(p,s,j,refined) for j in range(12) for p in PANELS for s in SEEDS]
        for (_,s,_,_),(rows,bills) in zip(jobs,pool.map(batch,jobs),strict=True):
            streams[s].extend(rows)
            costs.extend(bills)
        for s,future in tails:
            rows,proposals = future.result()
            streams[s].extend(rows)
            totals.extend(proposals)
    data = [r for s in streams for r in merge(streams[s],s)]
    data.extend(merge(streams['fresh']+streams['confirm'],'pooled'))
    save('training',[r for r in data if 'hits' not in r])
    data = [r for r in data if 'hits' in r]
    first = [r for r in data if r['panel'][8:]==HOLDOUT]
    data = [r for r in data if r['panel'][8:]!=HOLDOUT]
    if len(first)!=3*8*2 or len(data)!=3*176*(2+2*(len(OMITS)-1)):
        raise ValueError('Unexpected held-out cells.')
    save('holdout',first)
    save('complete',[r for r in data if r['omitted']=='none'])
    save('deletion',[r for r in data if r['omitted']!='none'])
    save('cost',costs)
    save('proposals',totals)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--refined',action='store_true')
    args = parser.parse_args()
    run(args.workers,args.refined)
