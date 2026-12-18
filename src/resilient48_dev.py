"""Rebuild historical XMC moments for each acquisition stratum and both aggregates."""
from concurrent.futures import ProcessPoolExecutor
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import trim48_fit as dev
import paired48_study as study
from resilient48_method import PRODUCTS, PREFIX, PANELS
from paired48_study import boot, budget, old, rare, assignments, EXTRA

WINDOWS = (*old.WINDOWS, *EXTRA)


def extended(a):
    return np.column_stack([a, *(a[:,i]*a[:,j] for i,j in PRODUCTS)])


def grouped(panel, window, boards, columns, conditional=False):
    frame, selected, variance, stops = assignments(panel,window,boards,columns)
    if conditional:
        good = np.flatnonzero(stops[.5]==48)[:180000]
        if len(good)!=180000:
            raise ValueError('Insufficient historical draws.')
        boards,selected,stops = boards[good],selected[good],{.5:stops[.5][good]}
    result = {}
    for n in sorted({PREFIX[t] for t in stops}):
        ids = boards[:,:n]
        y,v = frame[ids],variance[ids]
        med = np.median(y,axis=1)
        z = selected[:,:n]-y
        residual = (dev.rule.prior.old.weight(y,med[:,None],v)*z).mean(1)
        args = dev.base.columns(panel,window,ids,y,med,z,v,residual)
        extra = list(dev.bounded(y-med[:,None]))
        for target,ns in stops.items():
            if PREFIX[target]!=n:
                continue
            rest = dev.terms(ns,target,*args[:12])
            x = np.stack(np.broadcast_arrays(med-frame.mean(),*rest,*args[12:],*extra),axis=1)
            for stop in ((48,) if conditional else (('all',) if window in EXTRA else (24,36,48))):
                gram = 0
                for j in range(0,len(x),10000):
                    part = x[j:j+10000]
                    if stop!='all':
                        part = part[ns[j:j+10000]==stop]
                    a = extended(part)
                    gram += a.T@a
                result[panel+'_'+window,target,stop] = gram
    return result


def job(args):
    panel,j,exe = args
    if j==-1:
        seed = dev.prev.TAIL['fresh']*10+old.PANELS.index(panel)
        data = subprocess.run([exe,str(seed),'180032'],input=rare.payload(panel),
                              stdout=subprocess.PIPE,check=True)
        records = np.frombuffer(data.stdout,dtype=rare.RECORD)
        lookup = np.full(512,-1,dtype=int)
        lookup[budget.TRIPLE_MASK] = np.arange(84)
        result = []
        for i,w in enumerate(old.WINDOWS):
            part = records[records['window']==i]
            masks = budget.BITS[part['perm'][:,boot.BLOCK]].sum(2)
            result.append(grouped(panel,w,part['ids'],np.tile(lookup[masks],(1,4)),True))
        return result
    seed = dev.prev.SEEDS['fresh']*100+j
    if panel=='XMC2015':
        boards,cols,_ = old.study.fit.draw15(seed,200000)
    else:
        boards,cols = budget.draw(panel,seed,200000)
    return [grouped(panel,w,boards,cols) for w in (EXTRA if j>=6 else old.WINDOWS)]


def collect(workers=2):
    study.verify()
    stats = {}
    with TemporaryDirectory() as tmp, ProcessPoolExecutor(max_workers=workers) as pool:
        exe = rare.build(tmp)
        jobs = [(p,j,exe) for j in range(7) for p in PANELS]+[(p,-1,exe) for p in PANELS]
        for j,blocks in zip(jobs,pool.map(job,jobs),strict=True):
            if j[1]==-1:
                for name,t,k in list(stats):
                    if k==24 and t==.5 and (name,t,'all') not in stats:
                        stats[name,t,'early'] = stats[name,t,24]+stats[name,t,36]
                        stats[name,t,'all'] = stats[name,t,'early']+stats[name,t,48]
            for block in blocks:
                for key,gram in block.items():
                    stats[key] = gram if j[1]==-1 else stats.get(key,0.)+gram
    for name,t,k in list(stats):
        if k==24 and t!=.5:
            stats[name,t,'early'] = stats[name,t,24]+stats[name,t,36]
            stats[name,t,'all'] = stats[name,t,'early']+stats[name,t,48]
    if len(stats)!=176:
        raise ValueError('Expected 176 training cells.')
    return stats
