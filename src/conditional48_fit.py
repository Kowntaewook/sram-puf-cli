"""Fit signed conditional rank intervals. Selection and calibration draws are separate."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math
import sys
from tempfile import TemporaryDirectory

import numpy as np

import boot
import budget48_rare as rare
import budget48_report as report
import budget48_study as b
import conditional48_method as rule
import taltech

PANELS = ('XMC2015','XMC2016','STM32')
STREAMS = 8
RARE_RUN = (2027080100,40000000)
SEEDS = (20270801,20270802)
BATCH = 50000


def write(name,rows):
    rule.OUT.mkdir(exist_ok=True,parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


@lru_cache(None)
def values(panel):
    return np.array(boot.load_scores(panel)['no_first']) if panel=='XMC2015' else b.stopping_table(panel)


@lru_cache(None)
def pairs(panel):
    if panel!='XMC2015':
        return np.asarray(b.previous.pair_values(panel))
    cols = boot.COLUMNS[37:]+boot.COLUMNS[9:37]
    bits = boot.metadata(panel)['bits']
    y = np.array([[100*int(r[k])/bits for k in cols] for r in taltech.read_csv(boot.DATA/'boot_pairs.csv')
                  if r['chip']==panel])
    if not np.allclose(y[:,boot.TRIPLE_PAIRS].mean(axis=2),values(panel),rtol=0,atol=1e-12):
        raise ValueError('과거 9회 점수와 쌍별 점수가 다릅니다.')
    return y


def assignments(p,seed,count):
    if p!='XMC2015':
        boards,cols = b.draw(p,seed,count)
        return values(p)[boards,cols],b.stopping(p,boards,cols)
    # Its panel has one additional board. Draw a separate permutation of all 144.
    # Same random permutation stream as the locked run, without loading 2016 scores.
    order = np.random.default_rng([seed,0,1]).permuted(
        np.broadcast_to(np.arange(9,dtype=np.int16),(count,9)),axis=1)
    key = np.full(512,-1,dtype=np.int16)
    key[b.TRIPLE_MASK] = np.arange(84)
    cols = np.tile(key[b.BITS[order[:,np.asarray(boot.BLOCK)]].sum(axis=2)],(1,4))
    v = values(p)
    boards = np.random.default_rng([seed,2015]).permuted(
        np.broadcast_to(np.arange(len(v),dtype=np.int16),(count,len(v))),axis=1)[:,:48]
    x = v[boards,cols]
    stops = {t:np.full(count,48,dtype=int) for t in (.4,.3,.2)}
    for n in (36,24):
        se = x[:,:n].std(1,ddof=1)/math.sqrt(n)
        for t in stops:
            stops[t][se<=t] = n
            for i in np.flatnonzero(abs(se-t)<1e-11):
                stops[t][i] = b.relative.observe(x[i].tolist(),t).boards
    return x,stops


def anchors(x,trims):
    ordered = np.sort(x,axis=1)
    n = x.shape[1]
    return [ordered[:,k:n-k].mean(1) for k in (n//12*d if n!=8 else d for d in trims)]


def errors(samples,trims,truth):
    return np.asarray(anchors(samples,trims))-truth


def quantiles(a):
    k = (len(a)+1)//40
    if k<1:
        raise ValueError('꼬리 표본 수가 부족합니다.')
    ordered = np.partition(a,(k-1,len(a)-k))
    return float(ordered[k-1]),float(ordered[-k])


def choose(panel,t,n,dev,fit):
    trims = (0,1,2,3) if n==8 else rule.TRIMS
    rows = []
    for trim,a in zip(trims,dev):
        left,right = quantiles(a)
        rows.append(dict(panel=panel,target=t,stop=n,trim=trim,trials=len(a),width_pp=right-left))
    best = min(rows,key=lambda r:(r['width_pp'],r['trim']))
    selected = fit[trims.index(best['trim'])]
    left,right = quantiles(selected)
    cal = dict(**best,cal_trials=len(selected),left_error=left,right_error=right,cal_width_pp=right-left)
    for row,data in zip(rows,fit):
        a,bound = quantiles(data)
        row.update(cal_trials=len(data),left_error=a,right_error=bound,cal_width_pp=bound-a)
    return rows,[cal]


def regular(panel):
    truth = values(panel).mean()
    targets = [t for p,t in rule.FOCUS if p==panel.replace('2015','2016') and (p,t)!=('STM32',.2)]
    groups = {(t,n):[] for t in targets for n in (24,36)}
    if panel!='STM32':
        groups['pairs',8] = []
    for seed,blocks in zip(SEEDS,(3,20)):
        banks = {key:[] for key in groups}
        for j in range(blocks):
            x,ns = assignments(panel,seed+100*j,BATCH)
            for n in (24,36):
                err = errors(x[:,:n],rule.TRIMS,truth)
                for t in targets:
                    banks[t,n].append(err[:,ns[t]==n])
            if panel!='STM32':
                v = pairs(panel).ravel()
                rng = np.random.default_rng([seed,j,2015 if panel=='XMC2015' else 2016,8])
                draws = v[rng.integers(len(v),size=(BATCH,8))]
                banks['pairs',8].append(errors(draws,range(4),truth))
        for key in groups:
            groups[key].append(np.concatenate(banks[key],axis=1))
    print(panel,flush=True)
    return [choose(panel,t,n,*parts) for (t,n),parts in groups.items()]


def paths(exe,seed,count,workers):
    jobs = [(exe,seed+j,count) for j in range(STREAMS)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return [records[records[:,0]==2] for records in pool.map(rare.paths,jobs)]


def sparse(workers):
    with TemporaryDirectory() as tmp:
        streams = paths(rare.build(tmp),*RARE_RUN,workers)
    parts = []
    panel = 'STM32'
    v = values(panel)
    for block,subset in enumerate((streams[:2],streams[2:])):
        records = np.concatenate(subset)
        boards,cols = rare.complete(records,20270803+block)
        x = v[boards,cols]
        parts.append({n:errors(x[records[:,1]==n,:n],rule.TRIMS,v.mean()) for n in (24,36)})
    return [choose(panel,.2,n,parts[0][n],parts[1][n]) for n in (24,36)]


if __name__=='__main__':
    report.verify()
    workers = int(sys.argv[1]) if len(sys.argv)>1 else 5
    with ProcessPoolExecutor(max_workers=min(workers,3)) as pool:
        banks = [item for group in pool.map(regular,PANELS) for item in group]
    banks.extend(sparse(workers))
    for j,name in enumerate(('choices','calibration')):
        write(name,[r for rows in banks for r in rows[j]])
