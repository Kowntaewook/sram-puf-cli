"""Independent small-frame replay. Read a pinned archive in memory and export aggregates."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import io
import math
from pathlib import Path
import re
import sys
from zipfile import ZipFile

import numpy as np

import boot
import budget48_study as b
import portable48_fit as fit
import portable48_method as method
import portable48_study as study
import taltech

SHA256 = '20178610ee0451a7a9f62f28b15e0492c8be35e769d7cc4bbc04398491e03916'
FOLDERS = ((10,1,'RoomTemp_UNO_10Boards_Temp'),(8,0,'RoomTemp_UNO_8Boards_Volt'))
LAST = np.array([0]+[1+i.bit_length() for i in range(1,512)])
BATCH = 5000


def record(data):
    rows = list(csv.reader(io.StringIO(data.decode('utf-8-sig'))))
    if len(rows)!=1024 or any(len(r)!=10 or r[-1] or set(r[1:9])-{'0','1'} for r in rows):
        raise ValueError('Expected 1024 address rows with eight binary columns.')
    rows.sort(key=lambda r:int(r[0]))
    if [int(r[0]) for r in rows]!=list(range(665,1689)):
        raise ValueError('Missing, repeated or incompatible memory addresses.')
    return np.array([r[1:9] for r in rows],dtype=np.uint8)


def frames(path):
    taltech.check_hash(path,SHA256)
    seen = set()
    with ZipFile(path) as z:
        for n,start,folder in FOLDERS:
            files = defaultdict(dict)
            for name in z.namelist():
                if not name.startswith('Raw_data_UNO/'+folder+'/') or not name.endswith('.csv'):
                    continue
                repeat,board = map(int,re.search(r'1024_(\d+).*?BrId(\d+)',name).groups())
                if repeat in files[board]:
                    raise ValueError('Duplicate observation.')
                files[board][repeat] = name
            if len(files)!=n or seen.intersection(files):
                raise ValueError('Unexpected board count or overlapping identifiers.')
            seen.update(files)
            matrix = []
            for _,group in sorted(files.items()):
                if sorted(group)!=list(range(start,start+15)):
                    raise ValueError('Expected 15 consecutive repeats.')
                data = [record(z.read(group[i])) for i in sorted(group)[1:10]]
                matrix.append([100*np.mean(data[i]!=data[j]) for i,j in boot.PAIRS])
            yield np.array(matrix)


def stratified(y):
    size,n,r = y.shape
    center = y.mean((1,2))
    half = method.check_panel(n,r)*np.sqrt(y.var(axis=2,ddof=1).mean(1)/(n*r))
    return center,half


def simulate(v,seed,design,r,bits=None,sweep=False):
    n = len(v)
    rng = np.random.default_rng([seed,n,design,r])
    bit_rng = np.random.default_rng([seed,n,design,r,128])
    truth = v.mean()
    hits = invalid = 0
    width = squared = 0.
    for begin in range(0,study.COUNT,BATCH):
        count = min(BATCH,study.COUNT-begin)
        if design:
            cols = rng.integers(36,size=(count,n,r))
            scores = v[np.arange(n)[None,:,None],cols]
            if bits:
                scores = bit_rng.binomial(bits,scores/100)*100/bits
            center,half = stratified(scores)
            masks = np.bitwise_or.reduce(b.PAIR_MASK[cols[:BATCH]],axis=2) if not begin else None
        else:
            labels = rng.integers(n,size=(count,r))
            cols = rng.integers(36,size=(count,r))
            y = v[labels,cols]
            center = y.mean(1)
            half = b.model.T[r]*y.std(axis=1,ddof=1)/math.sqrt(r)
            if not begin:
                masks = np.zeros((count,n),dtype=np.int16)
                np.bitwise_or.at(masks,(np.arange(count)[:,None],labels),b.PAIR_MASK[cols])
        if not begin:
            cost = dict(cost_trials=count,peak=int((masks>0).sum(1).max()),
                        boards=float((masks>0).sum(1).mean()),
                        records=float(b.COUNT[masks].sum(1).mean()),cycles=None if sweep else float(LAST[masks].sum(1).mean()))
        ok = half>0
        hits += int((ok&(abs(center-truth)<=half)).sum())
        invalid += int((~ok).sum())
        width += 2*half.sum()
        squared += ((center-truth)**2).sum()
    return dict(hits=hits,trials=study.COUNT,invalid=invalid,width_pp=width/study.COUNT,
                rmse_pp=math.sqrt(squared/study.COUNT),**cost)


def compare(job):
    v,design,r,*options = job
    if options:
        panel,bits,tests,sweep = options
    else:
        panel,bits,tests,sweep = f'UNO{len(v)}',None,study.TESTS,False
    label = dict(panel=panel,total=len(v),truth_pct=v.mean(),
                 method=('sample' if bits else 'stratified' if design else 'iid')+str(r),
                 pairs=r*len(v) if design else r)
    runs = {s:simulate(v,seed,design,r,bits,sweep) for s,seed in tests.items()}
    return pool_runs(label,runs)


def pool_runs(label,runs):
    merged = {}
    for k in next(iter(runs.values())):
        xs = [r[k] for r in runs.values()]
        if all(x is None for x in xs):
            merged[k] = None
        elif k in ('trials','hits','invalid','cost_trials'):
            merged[k] = sum(xs)
        elif k=='peak':
            merged[k] = max(xs)
        elif k=='rmse_pp':
            merged[k] = math.sqrt(sum(x*x for x in xs)/len(xs))
        else:
            merged[k] = sum(xs)/len(xs)
    runs['pooled'] = merged
    return [dict(sample=s,**label,**row,**b.ci.coverage(row['hits'],row['trials']))
            for s,row in runs.items()]


if __name__=='__main__':
    study.verify()
    jobs = [(v,design,r) for v in frames(Path(sys.argv[1]))
            for design,grid in ((0,(8,12,24,48)),(1,method.REPEATS)) for r in grid]
    with ProcessPoolExecutor(max_workers=int(sys.argv[2]) if len(sys.argv)>2 else 3) as pool:
        fit.write('external',[r for rows in pool.map(compare,jobs) for r in rows])
