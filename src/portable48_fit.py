"""Source-only cost and coverage screen. No 2016 or target-panel observations in choose()."""
from concurrent.futures import ProcessPoolExecutor
import json
import math
import sys

import numpy as np

import boot
import budget48_study as b
import conditional48_fit as source
import portable48_method as method
import taltech

TRAIN = 20271102
COUNT = 300000
TARGETS = (.5,.4,.3,.2)


def write(name,rows):
    method.OUT.mkdir(exist_ok=True,parents=True)
    (method.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def read(name):
    def parse(x):
        try:
            return json.loads(x) if x else None
        except ValueError:
            return x
    return [{k:parse(v) for k,v in r.items()} for r in taltech.read_csv(method.OUT/(name+'.csv'))]


def draw15(seed,count):
    v = source.values('XMC2015')
    boards = np.random.default_rng([seed,0]).permuted(
        np.broadcast_to(np.arange(len(v),dtype=np.int16),(count,len(v))),axis=1)[:,:48]
    order = np.random.default_rng([seed,1]).permuted(
        np.broadcast_to(np.arange(9,dtype=np.int16),(count,9)),axis=1)
    key = np.full(512,-1,dtype=np.int16)
    key[b.TRIPLE_MASK] = np.arange(84)
    cols = np.tile(key[b.BITS[order[:,np.asarray(boot.BLOCK)]].sum(axis=2)],(1,4))
    x = v[boards,cols]
    stops = {t:np.full(count,48,dtype=np.int16) for t in TARGETS}
    for n in (36,24):
        se = x[:,:n].std(1,ddof=1)/math.sqrt(n)
        for t in TARGETS:
            stops[t][se<=t] = n
            for i in np.flatnonzero(abs(se-t)<1e-11):
                stops[t][i] = b.relative.observe(x[i].tolist(),t).boards
    return boards,cols,stops


def calc(y,bits,total):
    n = y.shape[1]
    w = y*(100-y)/(bits-1) if bits else np.zeros_like(y)
    # Constant sampled counts give no finite studentized interval. Count as failures.
    bad = np.ptp(y,axis=1)==0
    center = y.mean(1)
    result = np.stack([center,center,center])
    if np.any(~bad):
        good = ~bad
        moments = b.moments(y[good],w[good])
        result[1:,good] = np.asarray(b.model.bounds(n,total,*moments,'cf'))
    return result,bad


def audit(rng,frame,boards,bits):
    y = frame[boards]
    if not bits:
        return y
    # For independent address / pair draws, this is the exact conditional count law.
    return rng.binomial(bits,y/100)*100/bits


def costs(cols,ns,n):
    extra = np.zeros_like(cols[:5000],dtype=np.int16)
    extra[:,:n] = 511
    return [b.charge('XMC2016',b.baseline('XMC2016',cols[:5000],ns[t][:5000]),extra)['added']
            for t in TARGETS]


def screen(bits):
    frame = source.pairs('XMC2015').mean(1)
    boards,cols,ns = draw15(TRAIN,COUNT)
    y = audit(np.random.default_rng([TRAIN,2,bits]),frame,boards,bits)
    rows = []
    for n in method.SIZES:
        triple,bad = calc(y[:,:n],bits,len(frame))
        hit = (triple[1]<=frame.mean())&(frame.mean()<=triple[2])&~bad
        price = math.fsum(costs(cols,ns,n))/len(TARGETS)
        for target in ('all',*TARGETS):
            mask = np.ones(len(hit),bool) if target=='all' else ns[target]<48
            trials,ok = int(mask.sum()),int(hit[mask].sum())
            rows.append(dict(n=n,bits=bits,target=target,trials=trials,hits=ok,
                             **b.ci.coverage(ok,trials),invalid=int(bad[mask].sum()),
                             width_pp=float((triple[2]-triple[1])[mask&~bad].mean()),extra_krw=price))
    return rows


def choose(rows):
    passed = []
    for n in method.SIZES:
        for bits in (*method.BITS,0):
            part = [r for r in rows if (r['n'],r['bits'])==(n,bits)]
            if len(part)!=5 or {r['target'] for r in part}!={'all',*TARGETS}:
                raise ValueError('Incomplete source screen.')
            if all(r['near'] and not r['invalid'] for r in part):
                main, = [r for r in part if r['target']=='all']
                margin = min(min(r['low_pct']-94.5,95.5-r['high_pct']) for r in part)
                passed.append(dict(n=n,bits=bits,extra_krw=main['extra_krw'],
                                   width_pp=main['width_pp'],margin_pp=margin))
    if not passed:
        raise ValueError('No eligible design.')
    return [dict(method=name,passed=len(passed),**min(passed,key=key)) for name,key in (
        ('economy',lambda r:(r['extra_krw'],r['width_pp'])),
        ('margin',lambda r:(-r['margin_pp'],r['extra_krw'])),
        ('narrow',lambda r:(r['width_pp'],r['extra_krw'])))]


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 3) as pool:
        rows = [row for batch in pool.map(screen,(*method.BITS,0)) for row in batch]
    write('screen',rows)
    write('selection',choose(rows))
