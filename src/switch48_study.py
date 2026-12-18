"""Replay one XMC center choice per allocation, with fixed measurement and stopping."""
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
from resilient48_study import invoices as original_invoices, OMITS
from switch48_method import PANELS, PREFIX, models, radius, METHODS, CONTROLS, OUT, direction, choose

SEEDS = dict(fresh=20300511,confirm=20300521)
TAIL = dict(fresh=20300531,confirm=20300541)
LOCK = {
    'src/switch48_method.py': 'de4383584ab48abbbbecdefc75e0f081a8f16481414aafdb1642b0936d42c6ae',
    'src/resilient48.json': 'c2625fe3a18cedf84671c4523ac9250a1d2f6f2ae9d7bafc8d908e52394c1da6',
    'src/resilient48_method.py': 'cf2a66b0611acd6aa5256f0efa1138d03184bf640bf717cf3185dcd2c2a8bb01',
    'src/resilient48_study.py': 'ced4eaa3d30bb14fff585c740d6c33419ab3638adff67a4e5217522e6fad0804',
    'validation/SWITCH48_PLAN.md': '57722ddfb51bf73e1c1174386d71e8b6bf93b38f1e3a7e67060b77471db1b26e',
    'results/resilient48/diagnosis.csv': 'a3ee53c4631ec5ac8e52448a79cc057ae246d045e7df6d08e833cc66a2705d89',
    'results/resilient48/ablation.csv': '66c9c7a83f8182e086e72ceb0d7de3b707f2ef437ce59e314facf393926aba95',
    'results/resilient48/complete.csv': 'ad69354cf0e23316e2704472ce7b8071bb6ae039a8ce8b0df017e487340d8e58',
}


def verify():
    study.verify()
    for path,digest in LOCK.items():
        study.taltech.check_hash(boot.ROOT/path,digest)


def write(name,rows):
    OUT.mkdir(exist_ok=True)
    (OUT/(name+'.csv')).write_bytes(study.taltech.csv_bytes(rows))


def profiles(panel,window,frame,boards,selected,variances,t,ns):
    med = np.empty(len(ns))
    x = np.empty((len(ns),96))
    for start in range(0,len(ns),10000):
        s = slice(start,start+10000)
        med[s],x[s],_,_ = study.prev.prev.design(frame,boards[s],selected[s],variances,panel,window,t,ns[s])
    return med,x


def decisions(x,t,source,training=False):
    """No frame mean or error enters this generator. Matrix columns are paired draws."""
    params = models()[source]
    half = radius(x.T,PREFIX[t])
    score = direction(x.T)
    neutral = score+2*(.4-x[:,61])
    extra = allowance(x[:,77]-x[:,78],x[:,61])
    b = np.array([[params[o][m] for m in CONTROLS] for o in OMITS])
    ix = np.flatnonzero(b.any(axis=(0,1)))
    shifts = b[:,:,ix]@x[:,ix].T
    for i,o in enumerate(OMITS):
        blend,reg = shifts[i]
        d = blend-reg
        pick = choose(d,score,half,b[i,0,61])
        centers = [blend,reg,np.where(pick,blend,reg)]
        choices = [True,False,pick]
        if not training:
            for mask in (choose(d,score,np.inf,-.20),choose(d,neutral,half,b[i,0,61])):
                centers.append(np.where(mask,blend,reg))
                choices.append(mask)
        yield o,centers,choices,params[o]['radius'][str(t)]+extra,half


def scores(panel,window,frame,boards,selected,variances,t,ns,conditional=False):
    med,x = profiles(panel,window,frame,boards,selected,variances,t,ns)
    opposite, = [p for p in PANELS if p!=panel]
    if conditional:
        strata = [(48,slice(None))]
    elif window in EXTRA:
        strata = [('all',slice(None))]
    else:
        strata = [(k,slice(None) if k=='all' else np.flatnonzero(mask))
                  for k,mask in old.study.old.strata(ns) if (t,k)!=(.5,48)]
    for source in (opposite,panel):
        training = source==panel
        for o,centers,choices,old_half,half in decisions(x,t,source,training):
            if training and o==window:
                continue
            errors = [med-frame.mean()+c for c in centers]
            for i,e in enumerate(errors):
                width = old_half if i==0 else half
                if training:
                    values = [e,e*e]
                else:
                    valid = np.isfinite(e)&np.isfinite(width)&(width>0)
                    values = [e,e*e,2*width,valid&(abs(e)<=width),~valid,
                              np.broadcast_to(choices[i],e.shape),abs(e)<=half]
                    if i in (0,1):
                        # Save paired differences for switch vs each control, before aggregation.
                        diff = errors[2]-e
                        values.extend((diff**2,(diff*(errors[2]+e))**2))
                for k,mask in strata:
                    if training and window not in EXTRA and k in ('all','early'):
                        continue
                    ident = panel+'_'+window,t,k,METHODS[i],o,source
                    yield ident,(len(e[mask]),*(v[mask].sum() for v in values))


def invoices(*args):
    bills = list(original_invoices(*args))
    yield from (r for r in bills if r['method'] in ('fixed46','balanced',*CONTROLS))
    ref = next(r for r in bills if r['method']=='regularized')
    yield dict(ref,method='switch')


def batch(job):
    panel,sample,j = job
    seed = SEEDS[sample]*100+j
    boards,cols = draw(panel,seed,100000)
    rows,costs = [],[]
    for window in (old.WINDOWS if j<6 else EXTRA):
        f,x,v,stops = assignments(panel,window,boards,cols)
        for t,ns in stops.items():
            rows.extend(scores(panel,window,f,boards,x,v,t,ns))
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
        rows.extend(scores(panel,w,f,boards[ids],x[ids],v,.5,stops[.5][ids],True))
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
            width,hits,invalid,picks,cross,*paired = other
            z = NormalDist().inv_cdf(1-.05/(176 if omit=='none' else 1760))
            p = hits/n
            low = (p+z*z/(2*n)-z*sqrt((p*(1-p)+z*z/(4*n))/n))/(1+z*z/n)
            d2,q2 = paired or (0.,0.)
            row.update(hits=int(hits),invalid=int(invalid),blend_count=int(picks),cross_hits=int(cross),
                       width_pp=width/n,coverage_pct=100*p,simultaneous_low_pct=100*low,
                       switch_diff_second=d2/n,switch_mse_diff_second=q2/n)
        yield row


def run(workers):
    verify()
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
    write('training',[r for r in data if 'hits' not in r])
    data = [r for r in data if 'hits' in r]
    if len(data)!=3*176*len(OMITS)*len(METHODS):
        raise ValueError('Unexpected number of held-out results.')
    write('complete',[r for r in data if r['omitted']=='none'])
    write('deletion',[r for r in data if r['omitted']!='none'])
    write('cost',costs)
    write('proposals',totals)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args().workers)
