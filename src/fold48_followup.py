"""Independent paired coverage replay for the one-step source-only width amendment."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import sqrt
from statistics import NormalDist
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from fold48_buffer import radius, original as rule
import fold48_study as study
from fold48_study import old, rare, budget, boot, assignments
from interval_method import coverage

SEEDS = dict(first=20300111, second=20300121)
TAIL = dict(first=20300131, second=20300141)
Z = NormalDist().inv_cdf(1-.05/176)


def error(panel, window, frame, boards, selected, variance, n, source):
    """Evaluate just the five nonzero terms of the frozen fit."""
    b = rule.models()[source]['small']
    if [i for i,w in enumerate(b) if w] != [0,16,61,88,89]:
        raise ValueError('Transfer basis changed.')
    ids = boards[:,:n]
    y = frame[ids]
    med = np.median(y,axis=1)
    d = y-med[:,None]
    weight = rule.prior.old.weight(y,med[:,None],variance[ids])
    residual = (weight*(selected[:,:n]-y)).mean(1)
    signal = (d.mean(1)-.09-.7*residual).clip(-.4,.4)
    bounded = d.clip(-.4,.4)
    third = study.prev.narrow.profile(panel,window)[0][ids].mean(1)
    shift = (b[0]+b[16]*signal+b[61]*third+b[88]*bounded.mean(1)
             +b[89]*np.abs(bounded).mean(1))
    return med+shift-frame.mean()


def tally(panel, window, sample, boards, cols, conditional=False):
    source, = [p for p in rule.PANELS if p!=panel]
    f,x,v,stops = assignments(panel,window,boards,cols)
    if conditional:
        ids = np.flatnonzero(stops[.5]==48)[:rare.COUNT]
        if len(ids)!=rare.COUNT:
            raise ValueError('Insufficient conditional draws.')
        boards,x,stops = boards[ids],x[ids],{.5:stops[.5][ids]}
    errors = {}
    for t,ns in stops.items():
        n = rule.PREFIX[t]
        if n not in errors:
            errors[n] = error(panel,window,f,boards,x,v,n,source)
        half = radius(source,t)
        before = rule.RADII[source]['small'][t]
        groups = [(48,ns==48)] if conditional else old.study.old.strata(ns)
        for k,mask in groups:
            if not conditional and k==48 and t==.5:
                continue
            e = errors[n][mask]
            if not np.isfinite(e).all():
                raise ValueError('Invalid transfer center.')
            yield dict(panel=panel+'_'+window, training=source, sample=sample, target=t, stop=k,
                       trials=len(e), hits=int((abs(e)<=half).sum()),
                       base_hits=int((abs(e)<=before).sum()), under=int((e < -half).sum()),
                       over=int((e > half).sum()), total=e.sum(), squared=e@e)
            if window in study.EXTRA:
                break


def batch(job):
    panel,sample,j = job
    seed = SEEDS[sample]*100+j
    if panel=='XMC2015':
        boards,cols,_ = old.study.fit.draw15(seed,100000)
    else:
        boards,cols = budget.draw(panel,seed,100000)
    return [r for w in (old.WINDOWS if j<6 else study.EXTRA)
            for r in tally(panel,w,sample,boards,cols)]


def tail(exe,panel,sample):
    seed = TAIL[sample]*10+old.PANELS.index(panel)
    data = subprocess.run([exe,str(seed),str(rare.COUNT+32)],
                          input=rare.payload(panel),stdout=subprocess.PIPE,check=True)
    rows = np.frombuffer(data.stdout,dtype=rare.RECORD)
    lookup = np.full(512,-1,dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    output = []
    for j,w in enumerate(old.WINDOWS):
        part = rows[rows['window']==j]
        boards,perms = part['ids'],part['perm']
        if (len(part)!=rare.COUNT+32 or np.any(np.diff(np.sort(boards,axis=1),axis=1)==0)
                or np.any(np.sort(perms,axis=1)!=np.arange(9))):
            raise ValueError('Invalid conditional draw.')
        masks = budget.BITS[perms[:,boot.BLOCK]].sum(2)
        cols = np.tile(lookup[masks],(1,4))
        output.extend(tally(panel,w,sample,boards,cols,True))
    return output


def combine(rows,sample):
    cells = defaultdict(list)
    for row in rows:
        if sample=='pooled' or row['sample']==sample:
            cells[row['panel'],row['training'],row['target'],row['stop']].append(row)
    if len(cells)!=176:
        raise ValueError('Incomplete follow-up.')
    for (panel,source,t,k),group in cells.items():
        totals = {name:sum(r[name] for r in group)
                  for name in ('trials','hits','base_hits','under','over','total','squared')}
        n = totals['trials']
        p = totals['hits']/n
        low = (p+Z*Z/(2*n)-Z*sqrt((p*(1-p)+Z*Z/(4*n))/n))/(1+Z*Z/n)
        yield dict(panel=panel,training=source,sample=sample,target=t,stop=k,
                   method='fold_buffered',bias_pp=totals.pop('total')/n,
                   rmse_pp=sqrt(totals.pop('squared')/n),**totals,
                   base_width_pp=2*rule.RADII[source]['small'][t],width_pp=2*radius(source,t),
                   base_pct=100*totals['base_hits']/n,**coverage(totals['hits'],n),
                   simultaneous_low_pct=100*low)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    study.verify()
    with ProcessPoolExecutor(max_workers=args.workers) as pool, TemporaryDirectory() as tmp:
        exe = rare.build(tmp)
        tails = [pool.submit(tail,exe,p,s) for p in rule.PANELS for s in SEEDS]
        jobs = [(p,s,j) for p in rule.PANELS for s in SEEDS for j in range(12)]
        rows = [row for part in pool.map(batch,jobs) for row in part]
        rows.extend(row for job in tails for row in job.result())
    study.write('followup',[row for s in (*SEEDS,'pooled') for row in combine(rows,s)])
