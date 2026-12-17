"""Validate the locked 48-board designs and charge only for the union of records."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math
import sys

import numpy as np

import boot
import budget48_study as b
import budget48_method as model
import efficiency_plan as plan
import interval_method as ci
import interval_study as prior
import taltech

LOCK = {
    'src/budget48_method.py':'cf7140af21cbf50e261b7f4a16b4fb7d75ec816b2588676f2b7974c00b2252d3',
    'src/budget48_study.py':'2b075f6ee5e047e92e9caa2077993bb26b7d3855b02190fe64450e997ad27069',
    'results/budget48/alternatives.csv':'d853561abd9d0c44b6c982f228c96c0dc482785f1ba42f6090a3d71ed1c02633',
    'results/budget48/grid_cost.csv':'e57cfc881825ad5241749f3a0e48c9c97ea0057655c303de26df2e53456f2547',
    'results/budget48/screen.csv':'da720c480ab278080590026029dc45671bee96e330355ec931852c22653f75b6',
    'results/budget48/selection.csv':'f169df0a36079504df178a35ac66578acf6350390906fe843bfc7726c42e7f75',
    'validation/BUDGET48_PLAN.md':'637a2352fca31c6c83a7cbb74d170ece71d743852d1d84c411981753cecfd312',
}


def verify():
    b.previous.verify()
    for path,sha in LOCK.items():
        taltech.check_hash(boot.ROOT/path,sha)
    if b.selection(b.read('screen'),b.read('grid_cost'),b.read('alternatives'))!=b.read('selection'):
        raise ValueError('고정한 비용 선택표와 다릅니다.')


@lru_cache(None)
def chosen(key):
    row, = [r for r in b.read('selection') if (r['held'] if r['design']=='grid' else r['target'])==key]
    return row['n'],row['k'],row['rule']


def score(trip,mask):
    e,lo,hi = (a[mask] for a in trip)
    if not np.isfinite([e,lo,hi]).all() or np.any(lo>hi):
        raise ValueError('잘못된 구간입니다.')
    n = len(e)
    hits = int(((lo<=0)&(hi>=0)).sum())
    return dict(trials=n,hits=hits,**ci.coverage(hits,n),width_pp=float((hi-lo).mean()),
                low_miss_pct=float(100*(hi<0).mean()),high_miss_pct=float(100*(lo>0).mean()),
                bias_pp=float(e.mean()),rmse_pp=float((e**2).mean()**.5),sparse=int(n<1000))


def summarize(sample,panel,trips,stops):
    out = []
    for name,trip in trips.items():
        for t,stop in stops.items():
            for k in ('all','early',24,36,48):
                mask = slice(None) if k=='all' else stop<48 if k=='early' else stop==k
                if k!='all' and not mask.any():
                    continue
                out.append(dict(sample=sample,panel=panel,target=t,stop=k,method=name,
                                **score(trip,mask),exceed_pct=float(100*(abs(trip[0][mask])>t).mean())))
    return out


def unrestricted(panel,N,seed,count):
    """Same independent 288-pair protocol as the previous study, without the board cap."""
    x = b.rng(panel,seed,990).integers(N*36,size=(count,288))
    extra = np.zeros((count,N),dtype=np.int16)
    np.bitwise_or.at(extra,(np.arange(count)[:,None],x//36),b.PAIR_MASK[x%36])
    return extra


def old_charge(panel,base,extra):
    old = b.invoice(panel,base)
    masks = extra.copy()
    masks[:,:48] |= base
    count = (masks!=0).sum(1)
    if panel=='STM32':
        cycles = b.COUNT[masks].sum(1)
        days = np.full(len(count),9)
    else:
        thru = (0,*(plan.XMC if panel=='XMC2016' else plan.TAL))
        runs = np.array([thru[i.bit_length()] for i in range(512)])[masks]
        cycles = runs.sum(1)
        if panel=='XMC2016':
            cfg = plan.inputs('base')
            days = [plan.session_days([int(x) for x in row if x],cfg['xmc_seconds'],cfg['xmc_hours_per_day'])
                    for row in runs]
    if panel in plan.CHIPS:
        cost = np.array([plan.bill(panel,'base',int(n),int(c),int(d))[0]
                         for n,c,d in zip(count,cycles,days)])
    else:
        cost = cycles
    diff = cost-old[2]
    return dict(unit='KRW' if panel in plan.CHIPS else 'cycles',cost_trials=len(base),peak=int(count.max()),
                before_boards=float(old[0].mean()),boards=float(count.mean()),before_cycles=float(old[1].mean()),
                cycles=float(cycles.mean()),before_cost=float(old[2].mean()),cost=float(cost.mean()),
                added=float(diff.mean()),added_mcse=float(diff.std(ddof=1)/math.sqrt(len(diff))))


def common(p,boards,seed,truth):
    bank,requests = {},{}
    for name,group in [('shared','pooled'),('holdout',prior.policy.PANELS[p])]:
        n,k,rule = chosen(group)
        if name=='holdout' and (n,k,rule)==chosen('pooled'):
            bank[name],requests[name] = bank['shared'],requests['shared']
            continue
        estimate,masks = b.fixed(p,boards,seed,n,k,truth)
        bank[name],requests[name] = estimate(rule),masks[:5000].copy()
        if name=='shared':
            bank['shared_t'] = estimate('t')
    return bank,requests


def cost(p,seed,sample,base,extras,reference,mode,t):
    def row(name,amount):
        return dict(sample=sample,panel=p,target=t,mode=mode,method=name,**amount)
    out = [row('cf_288',old_charge(p,base,reference))]
    for name,extra in extras.items():
        out.append(row(name,b.charge(p,base,extra)))
    return out


def calendar_arm(t,boards,seed,truth):
    n,k,rule = chosen(t)
    k0 = plan.PLANS[prior.plans()['STM32',t]].k
    bank = []
    for start in range(0,len(boards),5000):
        # Independent per block. The base and verification subsets share the ordered dates.
        part = boards[start:start+5000]
        f,old,extra = b.calendar(part,seed+100000*start,n,k0,k,truth)
        if not start:
            base,requests = old,extra
        bank.append(f(rule))
    return np.concatenate(bank,axis=1),base,requests


def experiment(job):
    p,v,truth = job
    costs,rows = [],[]
    data,ns,fixed = [],[],{}
    for sample,(seed,count) in b.TEST.items():
        boards,cols = b.draw(p,seed,count)
        stops = b.stopping(p,boards,cols)
        bank,requests = common(p,boards,seed,truth)
        reference = unrestricted(p,len(v),seed,5000)
        if p=='STM32':
            for size in (chosen(.2)[0],12):
                m = f'reserve_{size}'
                bank[m],extra = b.reserve(p,boards,seed,size,truth)
                requests[m] = extra[:5000].copy()
        for t,n in stops.items():
            base = b.baseline(p,cols[:5000],n[:5000])
            costs.extend(cost(p,seed,sample,base,requests,reference,'adaptive',t))
            if p=='STM32' and t!=.2:
                est,old,extra = calendar_arm(t,boards,seed,truth)
                fixed.setdefault(t,[]).append(est)
                rows.append(dict(sample=sample,panel=p,target=t,stop='fixed',method='calendar',
                                 **score(est,slice(None)),exceed_pct=float(100*(abs(est[0])>t).mean())))
                costs.extend(cost(p,seed,sample,old,{'calendar':extra,'shared':requests['shared']},
                                  reference,'calendar',t))
        data.append(bank)
        ns.append(stops)
        rows.extend(summarize(sample,p,bank,stops))
        print(sample,p,flush=True)
    combined = {m:np.concatenate([part[m] for part in data],axis=1) for m in data[0]}
    rows.extend(summarize('pooled',p,combined,{t:np.concatenate([part[t] for part in ns]) for t in ns[0]}))
    for t,parts in fixed.items():
        est = np.concatenate(parts,axis=1)
        rows.append(dict(sample='pooled',panel=p,target=t,stop='fixed',method='calendar',
                         **score(est,slice(None)),exceed_pct=float(100*(abs(est[0])>t).mean())))
    return rows,costs


def validate(workers):
    verify()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(experiment,prior.panels()))
    b.write('coverage',[r for rows,_ in parts for r in rows])
    b.write('cost',[r for _,costs in parts for r in costs])


if __name__=='__main__':
    validate(int(sys.argv[1]) if len(sys.argv)>1 else 4)
