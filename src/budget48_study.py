"""Compare verification designs with the original full finite population as target."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import combinations
import math
import sys

import numpy as np

import boot
import budget48_method as model
import efficiency_plan as plan
import interval_extension_study as previous
import interval_method as ci
import interval_study as prior
import relative
import taltech

OUT = taltech.OUT/'budget48'
PANELS = tuple(prior.policy.PANELS)
DEV = (20270601,160000)
TEST = {'fresh':(20270611,150000),'confirm':(20270621,150000)}
TRI = np.array(boot.TRIPLES)
BITS = 1<<np.arange(9)
COUNT = np.array([v.bit_count() for v in range(512)])
TRIPLE_MASK = BITS[TRI].sum(axis=1)
PAIR_MASK = BITS[np.array(boot.PAIRS)].sum(axis=1)


def write(name,rows):
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def rng(panel,seed,stream):
    return np.random.default_rng([seed,PANELS.index(panel),stream])


@lru_cache(None)
def table(panel,k):
    v = np.asarray(previous.pair_values(panel))
    groups = list(combinations(range(9),k))
    j = np.array([[boot.PAIRS.index(p) for p in combinations(g,2)] for g in groups])
    q = v[:,j]
    y = q.mean(2)
    d = q-y[:,:,None]
    if k==9:
        w = np.zeros_like(y)
    elif k==3:
        w = (4/9)*(d*d).sum(2)
    else:
        w = -((d@np.array(model.coefficients(k)))*d).sum(2)
    if k>=4 and not np.allclose(w.mean(1),y.var(1),rtol=0,atol=1e-12):
        raise ValueError('보드 내 분산 추정이 이론값과 맞지 않습니다.')
    # A single unbiased component can be negative. Only use its average in the total.
    return y,w,BITS[np.array(groups)].sum(1)


def draw(panel,seed,count):
    N = len(table(panel,3)[0])
    r = rng(panel,seed,0)
    boards = r.permuted(np.broadcast_to(np.arange(N,dtype=np.int16),(count,N)),axis=1)[:,:48].copy()
    r = rng(panel,seed,1)
    order = r.permuted(np.broadcast_to(np.arange(9,dtype=np.int16),(count,9)),axis=1)
    key = np.full(512,-1,dtype=np.int16)
    key[TRIPLE_MASK] = np.arange(84)
    cols = key[BITS[order[:,np.asarray(boot.BLOCK)]].sum(axis=2)]
    return boards,np.tile(cols,(1,4))


@lru_cache(None)
def stopping_table(panel):
    # Match the exact original float-to-tick conversion, including an SE threshold tie.
    return np.asarray(next(v for p,v,_ in prior.panels() if p==panel))


def stopping(panel,boards,cols):
    scores = stopping_table(panel)[boards,cols]
    stops = {t:np.full(len(boards),48,dtype=np.int16) for t in prior.TARGETS}
    for n in (36,24):
        se = scores[:,:n].std(1,ddof=1)/math.sqrt(n)
        for t in stops:
            passed = se<=t
            for i in np.flatnonzero(abs(se-t)<1e-11):
                values = [relative.ticks(float(x)) for x in scores[i,:n]]
                passed[i] = n*sum(v*v for v in values)-sum(values)**2<=n*n*(n-1)*round(t*relative.SCALE)**2
            stops[t][passed] = n
    return stops


def moments(y,w):
    m = y.mean(1)
    v = y-m[:,None]
    v2 = v*v
    var = v2.mean(1)
    if np.any(var<=0):
        raise ValueError('표본의 변동이 없습니다.')
    return m,var,w.mean(1),(v*v2).mean(1)/var**1.5,(v2*v2).mean(1)/var**2-3


def summarize(truth,center,lo,hi):
    return np.array((center-truth,lo-truth,hi-truth))


def dev(job):
    p,v,truth = job
    N = len(v)
    seed,count = DEV
    boards,_ = draw(p,seed,count)
    out = []
    for k in model.K:
        y,w,masks = table(p,k)
        cols = rng(p,seed,100+k).integers(len(masks),size=boards.shape,dtype=np.int16)
        Y,W = y[boards,cols],w[boards,cols]
        for n in model.SIZES:
            args = moments(Y[:,:n],W[:,:n])
            for rule in ('t','cf'):
                lo,hi = model.bounds(n,N,*args,rule)
                hits = int(((lo<=truth)&(truth<=hi)).sum())
                out.append(dict(panel=p,n=n,k=k,rule=rule,trials=count,hits=hits,
                                **ci.coverage(hits,count),width_pp=float((hi-lo).mean())))
    print('screen',p,flush=True)
    return out


def screen(workers):
    previous.verify()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        write('screen',[r for part in pool.map(dev,prior.panels()) for r in part])

def baseline(p,cols,n):
    masks = TRIPLE_MASK[cols]
    idx = np.arange(48)
    if p=='STM32':
        return np.where(idx<n[:,None],masks,masks & 255)
    return np.where(idx<n[:,None],masks,0)


def invoice(p,masks):
    boards = (masks!=0).sum(1)
    if masks.shape[1]!=48 or np.any(boards>48):
        raise ValueError('측정 보드 합집합이 48대를 넘습니다.')
    if p=='STM32':
        cycles = COUNT[masks].sum(1)
        days = np.full(len(masks),9)
    else:
        times = (0,*(plan.XMC if p=='XMC2016' else plan.TAL))
        lengths = np.array([times[i.bit_length()] for i in range(512)])[masks]
        cycles = lengths.sum(1)
        days = np.ones(len(masks),dtype=int)
        if p=='XMC2016':
            cfg = plan.inputs('base')
            cap = int(cfg['xmc_hours_per_day']*3600/cfg['xmc_seconds'])
            for i in np.flatnonzero(cycles>cap):
                days[i] = plan.session_days([int(v) for v in lengths[i] if v],
                                            cfg['xmc_seconds'],cfg['xmc_hours_per_day'])
    # Group identical invoices after resolving every board's last requested position.
    if p not in plan.CHIPS:
        return boards,cycles,cycles
    key = (boards*10000+cycles)*10+days
    ids,ix = np.unique(key,return_inverse=True)
    prices = [plan.bill(p,'base',int(x//100000),int(x//10%10000),int(x%10))[0] for x in ids]
    return boards,cycles,np.array(prices)[ix.ravel()]


def charge(p,old,extra):
    if old.shape!=extra.shape:
        raise ValueError('비용 표본의 크기가 다릅니다.')
    before,after = invoice(p,old),invoice(p,old|extra)
    diff = after[2]-before[2]
    if np.any(diff<0):
        raise ValueError('계산된 추가 비용이 음수입니다.')
    return dict(unit='KRW' if p in plan.CHIPS else 'cycles',cost_trials=len(old),
                peak=int(after[0].max()),before_boards=float(before[0].mean()),
                boards=float(after[0].mean()),before_cycles=float(before[1].mean()),
                cycles=float(after[1].mean()),before_cost=float(before[2].mean()),
                cost=float(after[2].mean()),added=float(diff.mean()),
                added_mcse=float(diff.std(ddof=1)/len(diff)**.5) if len(diff)>1 else None)


def fixed(p,boards,seed,n,k,truth):
    y,w,mask = table(p,k)
    cols = rng(p,seed,100+k).integers(len(mask),size=boards.shape,dtype=np.int16)[:,:n]
    ids = boards[:,:n]
    stats = moments(y[ids,cols],w[ids,cols])
    extra = np.zeros(boards.shape,dtype=np.int16)
    extra[:,:n] = mask[cols]
    def estimate(rule):
        lo,hi = model.bounds(n,len(y),*stats,rule)
        return summarize(truth,stats[0],lo,hi)
    return estimate,extra


def slots(labels,tail):
    """The first 36 board labels are fixed. Lazily assign new labels to the shuffled tail."""
    out = labels.copy()
    used = np.zeros(len(labels),int)
    for j in range(labels.shape[1]):
        new = labels[:,j]>=36
        for h in range(j):
            same = new & (labels[:,j]==labels[:,h])
            out[same,j] = out[same,h]
            new[same] = False
        out[new,j] = tail[new,used[new]]
        used[new] += 1
    return out


def reserve(p,boards,seed,size,truth):
    scores = np.array(previous.pair_values(p))
    r = rng(p,seed,210)
    labels = r.integers(len(scores),size=(len(boards),12))
    tail = r.permuted(np.broadcast_to(np.arange(36,48),labels.shape),axis=1)
    selected = slots(labels,tail)[:,:size]
    cols = r.integers(36,size=labels.shape)[:,:size]
    row = np.arange(len(boards))[:,None]
    y = scores[boards[row,selected],cols]
    m = y.mean(1)
    half = model.T[size]*y.std(axis=1,ddof=1)/math.sqrt(size)
    extra = np.zeros(boards.shape,dtype=np.int16)
    np.bitwise_or.at(extra,(row,selected),PAIR_MASK[cols])
    return summarize(truth,m,m-half,m+half),extra


def calendar(boards,seed,n,k0,k,truth):
    # Keep all k0 originally selected dates. Uniformly fill to k before acquisition.
    order = rng('STM32',seed,300+k0).permuted(np.broadcast_to(np.arange(9,dtype=np.int16),
                                                  (len(boards),n,9)),axis=2)
    old,extra = (np.zeros(boards.shape,dtype=np.int16) for _ in range(2))
    old[:,:n] = BITS[order[:,:,:k0]].sum(2)
    extra[:,:n] = BITS[order[:,:,:k]].sum(2)
    y,w,masks = table('STM32',k)
    ix = np.zeros(512,int)
    ix[masks] = np.arange(len(masks))
    cols = ix[extra[:,:n]]
    ids = boards[:,:n]
    stats = moments(y[ids,cols],w[ids,cols])
    def estimate(rule):
        lo,hi = model.bounds(n,len(y),*stats,rule)
        return summarize(truth,stats[0],lo,hi)
    return estimate,old,extra


def performance(a):
    err,lo,hi = a
    hits = int(((lo<=0)&(hi>=0)).sum())
    return dict(trials=len(err),hits=hits,**ci.coverage(hits,len(err)),
                width_pp=float((hi-lo).mean()),rmse_pp=float(np.mean(err*err)**.5))


def alternatives():
    p = 'STM32'
    _,v,truth = next(job for job in prior.panels() if job[0]==p)
    seed,count = DEV
    boards,cols = draw(p,seed,count)
    stops = stopping(p,boards,cols)
    rows = []
    for t in prior.TARGETS:
        if (name:=prior.plans()[p,t])=='skip':
            continue
        n,k0,_ = plan.PLANS[name]
        for k in range(k0,10):
            est,base,extra = calendar(boards,seed,n,k0,k,truth)
            cost = charge(p,base[:5000],extra[:5000])
            for rule in ('t','cf'):
                rows.append(dict(target=t,design='calendar',n=n,k=k,rule=rule,**performance(est(rule)),**cost))
    for size in model.SMALL:
        trip,extra = reserve(p,boards,seed,size,truth)
        cost = charge(p,baseline(p,cols[:5000],stops[.2][:5000]),extra[:5000])
        rows.append(dict(target=.2,design='reserve',n=size,k=2,rule='t',**performance(trip),**cost))
    write('alternatives',rows)

def read(name):
    import json
    def value(s):
        try:
            return json.loads(s)
        except ValueError:
            return s
    return [{k:value(v) for k,v in r.items()} for r in taltech.read_csv(OUT/(name+'.csv'))]


def grid_cost(p):
    seed,_ = DEV
    boards,cols = draw(p,seed,5000)
    stops = stopping(p,boards,cols)
    base = {t:baseline(p,cols,n) for t,n in stops.items()}
    rows = []
    for k in model.K:
        masks = table(p,k)[2]
        draws = rng(p,seed,100+k).integers(len(masks),size=boards.shape,dtype=np.int16)
        extra = np.zeros(boards.shape,dtype=np.int16)
        for n in model.SIZES:
            extra[:,:n] = masks[draws[:,:n]]
            for t,old in base.items():
                v = charge(p,old,extra)
                rows.append(dict(panel=p,target=t,n=n,k=k,**v))
    print('cost',p,flush=True)
    return rows


def selection(screen,cost,alternatives):
    groups = prior.policy.GROUPS
    fit = {(r['panel'],r['n'],r['k'],r['rule']):r for r in screen}
    pricing = {(r['panel'],r['target'],r['n'],r['k']):r['added']/r['before_cost'] for r in cost}
    out = []
    for held in ('pooled',*groups):
        train = [p for p in PANELS if prior.policy.PANELS[p]!=held]
        candidates = []
        for n in model.SIZES:
            for k in model.K:
                scores = []
                for g in groups:
                    if g!=held:
                        scores.append(math.fsum(pricing[p,t,n,k] for p in train if prior.policy.PANELS[p]==g
                                              for t in prior.TARGETS)/(4*sum(prior.policy.PANELS[p]==g for p in train)))
                for rule in ('t','cf'):
                    rows = [fit[p,n,k,rule] for p in train]
                    if all(r['near'] for r in rows):
                        candidates.append((sum(scores)/len(scores),sum(r['width_pp'] for r in rows),n,k,rule))
        if not candidates:
            raise ValueError('검증 가능한 공통 후보가 없습니다.')
        price,_,n,k,rule = min(candidates)
        out.append(dict(design='grid',held=held,train='+'.join(g for g in groups if g!=held),target='all',
                        n=n,k=k,rule=rule,passed=len(candidates),increment=price))
    for t in prior.TARGETS:
        rows = [r for r in alternatives if r['target']==t and r['near']]
        if not rows:
            raise ValueError('해당 날짜 설계의 통과 후보가 없습니다.')
        best = min(rows,key=lambda r:(r['added'],r['width_pp'],r['rule']))
        out.append(dict(design=best['design'],held='local',train='STM32',target=t,
                        n=best['n'],k=best['k'],rule=best['rule'],passed=len(rows),
                        increment=best['added']/best['before_cost']))
    return out


def choose(workers):
    previous.verify()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        cost = [r for part in pool.map(grid_cost,PANELS) for r in part]
    write('grid_cost',cost)
    write('selection',selection(read('screen'),cost,read('alternatives')))


if __name__=='__main__':
    workers = int(sys.argv[1]) if len(sys.argv)>1 else 5
    screen(workers)
    alternatives()
    choose(workers)
