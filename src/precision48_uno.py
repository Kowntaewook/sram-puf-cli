"""Thermal replay on the pinned UNO archive. Export aggregates only."""
import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

import boot
import budget48_study as b
import portable48_sweeps as sweeps
import portable48_uno as uno
import precision48_method as rule
import precision48_design as design
import precision48_study as study

COUNT = 300000
SLOTS = np.arange(10)
PAIRS = np.asarray(boot.PAIRS)
WARM_MASKS = np.array([3 | (1<<(i-1)) | (1<<(j-1)) for i,j in rule.WARM])


def grids(path):
    _,v,levels = next(sweeps.sweeps(path))  # includes SHA-256 and layout checks
    yield 'Temperature',v,levels
    swap = [0,6,2,3,4,5,1,7,8]
    order = [boot.PAIRS.index(tuple(sorted((swap[i],swap[j])))) for i,j in boot.PAIRS]
    yield 'Swap2and7',v[:,order],[levels[i] for i in swap]
    with ZipFile(path) as z:
        boards = defaultdict(dict)
        for name in z.namelist():
            if name.startswith('Raw_data_UNO/CollectedDataAcrossTemperature') and name.endswith('.csv'):
                board = int(re.search(r'BrId(\d+)',name).group(1))
                level = float(re.search(r'@(-?[0-9.]+)C',name).group(1))
                boards[board][level] = name
        spare = sorted(set(next(iter(boards.values())))-set(levels))
        for offset in range(3):
            grid = spare[offset:27:3]
            scores = []
            for _,files in sorted(boards.items()):
                records = [uno.record(z.read(files[v])) for v in grid]
                scores.append([100*np.mean(records[i]!=records[j]) for i,j in boot.PAIRS])
            yield f'Grid{offset+1}',np.asarray(scores),grid


def diagnosis(v,levels):
    means = np.stack([v[:,(PAIRS==j).any(1)].mean(1) for j in range(9)],axis=1)
    board,j = np.unravel_index(means.argmax(),means.shape)
    mask = (PAIRS==j).any(1)
    inside,outside = v[board,mask],v[board,~mask]
    var = v.var(1)
    return board,mask,dict(rank=int(j+1),temperature_c=levels[j],affected_pairs=int(mask.sum()),
                           inside_min_pct=inside.min(),inside_max_pct=inside.max(),
                           outside_min_pct=outside.min(),outside_max_pct=outside.max(),
                           board_sd_pp=np.sqrt(var[board]),variance_share_pct=100*var[board]/var.sum(),
                           miss_probability_pct=100*(1-mask.mean())**3)


def table(v):
    # Each column represents one possible draw on the other seven positions.
    scores = []
    for i,j in rule.WARM:
        ix = [boot.PAIRS.index(pair) for pair in combinations((0,1,i-1,j-1),2)]
        scores.append(rule.weighted(*v[:,ix].T))
    table = np.stack(scores,axis=1)
    if not np.allclose(table.mean(1),v.mean(1),atol=1e-12,rtol=0):
        raise ValueError('The weighted board mean changed the target.')
    return table


def thermal(bank,rng,size,distinct=False):
    # Only the k replicated boards receive a second draw.
    k = rule.REPEATED
    repeat = rng.permuted(np.broadcast_to(SLOTS,(size,10)),axis=1)[:,:k]
    ids = np.arange(size)[:,None]
    first = rng.integers(21,size=(size,10))
    second = rng.integers(20 if distinct else 21,size=(size,k))
    if distinct:
        second += second>=first[ids,repeat]
    scores = bank[SLOTS,first]
    diff = bank[repeat,second]-scores[ids,repeat]
    scores[ids,repeat] += diff/2
    masks = WARM_MASKS[first]
    masks[ids,repeat] |= WARM_MASKS[second]
    half = (design.distinct_half if distinct else rule.thermal_half)((diff**2).sum(axis=1))
    return scores.mean(1),half,b.COUNT[masks].sum(1)


def draw(v,seed,diag=None,count=COUNT,follow=False):
    rng = np.random.default_rng([seed,10,1,3])
    bits = np.random.default_rng([seed,10,1,3,128])
    cold = np.random.default_rng([seed,10,rule.REPEATED,805])
    distinct = np.random.default_rng([seed,10,rule.REPEATED,806])
    bank = table(v)
    out = defaultdict(list)
    for start in range(0,count,uno.BATCH):
        size = min(uno.BATCH,count-start)
        cols = rng.integers(36,size=(size,10,3))
        full = v[SLOTS[:,None],cols]
        sampled = bits.binomial(128,full/100)*100/128
        masks = np.bitwise_or.reduce(b.PAIR_MASK[cols],axis=2)
        reads = b.COUNT[masks].sum(1)
        for method,y in [('sample3',sampled),('full3',full)]:
            center,half = uno.stratified(y)
            out[method].append(np.array([center-v.mean(),half,reads]))
        if diag is None:
            center,half,reads = thermal(bank,cold,size)
            out['cold2'].append(np.array([center-v.mean(),half,reads]))
            if follow:
                center,half,reads = thermal(bank,distinct,size,True)
                out['distinct'].append(np.array([center-v.mean(),half,reads]))
        else:
            board,mask = diag
            out['exposure'].append(mask[cols[:,board]].sum(1))
    return {k:np.concatenate(rows,axis=-1) for k,rows in out.items()}


def metrics(trip,ref):
    err,half,reads = trip
    good = half>0
    hit = good & (abs(err)<=half)
    baseline = (ref[1]>0)&(abs(ref[0])<=ref[1])
    n,ok = len(hit),int(hit.sum())
    delta = hit.astype(int)-baseline
    return dict(trials=n,hits=ok,**b.ci.coverage(ok,n),invalid=int((~good).sum()),
                width_pp=2*half.mean(),bias_pp=err.mean(),rmse_pp=np.sqrt(np.mean(err**2)),
                estimate_low_pct=100*((err<-half)&good).mean(),
                estimate_high_pct=100*((err>half)&good).mean(),
                gained=int((delta>0).sum()),lost=int((delta<0).sum()),delta_pp=100*delta.mean(),
                paired_mcse_pp=100*delta.std(ddof=1)/np.sqrt(n),peak=10,records=reads.mean(),
                max_records=int(reads.max()))


def historical(v,levels):
    board,mask,summary = diagnosis(v,levels)
    study.write('diagnosis',[summary])
    runs = [draw(v,seed,(board,mask)) for seed in (20280211,20280221)]
    exposure = np.concatenate([r['exposure'] for r in runs])
    rows = []
    ref = np.concatenate([r['sample3'] for r in runs],axis=1)
    for name in ('sample3','full3'):
        sample = np.concatenate([r[name] for r in runs],axis=1)
        for times in ('all',0,1,2,3):
            ix = slice(None) if times=='all' else exposure==times
            rows.append(dict(method=name,exposure=times,**metrics(sample[:,ix],ref[:,ix])))
    old, = [r for r in study.fit.read('check_small') if
            (r['panel'],r['method'],r['sample'])==('Temperature','sample3','pooled')]
    if rows[0]['hits']!=old['hits'] or rows[0]['trials']!=old['trials']:
        raise ValueError('The previous temperature baseline did not reproduce.')
    study.write('exposure',rows)


def run(path,follow=False):
    study.verify()
    rows,grids_used = [],[]
    for name,v,levels in grids(path):
        if name=='Temperature' and not follow:
            historical(v,levels)
        grids_used.extend(dict(panel=name,rank=j,temperature_c=x) for j,x in enumerate(levels,1))
        seeds = study.FOLLOW if follow else study.SEEDS
        runs = {k:draw(v,seed,follow=follow) for k,seed in seeds.items()}
        pooled = {key:np.concatenate([r[key] for r in runs.values()],axis=1) for key in runs['fresh']}
        for sample,group in [*runs.items(),('pooled',pooled)]:
            for method,trip in group.items():
                rows.append(dict(sample=sample,panel=name,method=method,truth_pct=v.mean(),
                                 **metrics(trip,group['sample3'])))
        print(name,'done',flush=True)
    study.write('follow_uno' if follow else 'uno',rows)
    if not follow:
        study.write('levels',grids_used)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--follow',action='store_true')
    args = parser.parse_args()
    run(args.archive,args.follow)
