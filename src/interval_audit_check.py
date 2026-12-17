"""Independent confirmation of the selected 288-pair rule. See INTERVAL_AUDIT_CHECK.md."""
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np

import boot
import interval_extension_study as study
import interval_study as prior
import relative
import taltech

RUNS = {'fresh':20270511,'confirm':20270521}
COUNT = 200000


def triggers(panel,values,seed,count):
    """Independent permutations, same stopping rule. Recheck numerical ties on the old grid."""
    rng = np.random.Generator(np.random.PCG64([seed,8191,tuple(prior.policy.PANELS).index(panel)]))
    scores = np.asarray(values)
    columns = np.empty((9,9,9),dtype=int)
    for a in range(9):
        for b in range(9):
            for c in range(9):
                columns[a,b,c] = boot.INDEX.get(tuple(sorted((a,b,c))),-1)
    u,v,w = np.asarray(boot.BLOCK).T
    parts = {t:[] for t in prior.TARGETS}
    for j in range(0,count,2000):
        m = min(2000,count-j)
        boards = rng.permuted(np.broadcast_to(np.arange(len(values)),(m,len(values))),axis=1)[:,:36]
        order = rng.permuted(np.broadcast_to(np.arange(9),(m,9)),axis=1)
        block = columns[order[:,u],order[:,v],order[:,w]]
        path = scores[boards,np.tile(block,(1,3))]
        se = {n:path[:,:n].std(axis=1,ddof=1)/np.sqrt(n) for n in (24,36)}
        for t in prior.TARGETS:
            done = {}
            for n,x in se.items():
                done[n] = x<=t
                for k in np.flatnonzero(abs(x-t)<1e-11):
                    a = [relative.ticks(float(y)) for y in path[k,:n]]
                    done[n][k] = n*sum(y*y for y in a)-sum(a)**2<=n*n*(n-1)*round(t*relative.SCALE)**2
            parts[t].append(np.where(done[24],24,np.where(done[36],36,48)))
    return {t:np.concatenate(items) for t,items in parts.items()}


def intervals(panel,truth,seed,count):
    a = study.audit_rows(panel,seed,count)
    return {name:trip-truth for name,trip in a.items() if name.endswith('_288')}


def summary(panel,sample,bank,stops):
    masks = [] if sample=='rare' else [('all','all',slice(None))]
    for t,n in stops.items():
        for k in ('early',24,36,48):
            mask = n<48 if k=='early' else n==k
            if mask.any():
                masks.append((t,k,mask))
    return [dict(sample=sample,panel=panel,target=t,stop=k,method=m,against='t_288',
                 **study.stats(trip,bank['t_288'],mask))
            for t,k,mask in masks for m,trip in bank.items()]


def check(job):
    panel,values,truth = job
    banks,stops,rows = [],[],[]
    for sample,seed in RUNS.items():
        banks.append(intervals(panel,truth,seed,COUNT))
        stops.append(triggers(panel,values,seed,COUNT))
        rows.extend(summary(panel,sample,banks[-1],stops[-1]))
    rows.extend(summary(panel,'pooled',{m:np.concatenate([a[m] for a in banks],axis=1) for m in banks[0]},
                        {t:np.concatenate([x[t] for x in stops]) for t in prior.TARGETS}))
    if panel=='STM32':
        counts = {int(r['stop']):int(r['trials']) for r in taltech.read_csv(study.OUT/'rare.csv')
                  if r['sample']=='pooled' and r['target']=='0.2' and r['method']=='directional'
                  and r['stop']!='early'}
        n = np.repeat([24,36],[counts[24],counts[36]])
        rows.extend(summary(panel,'rare',intervals(panel,truth,20270531,len(n)),{.2:n}))
    print(panel,flush=True)
    return rows


if __name__=='__main__':
    study.verify()
    jobs = prior.panels()
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 6) as pool:
        study.write('audit',[r for part in pool.map(check,jobs) for r in part])
