"""Paired XMC replay, including separate rejection sampling for the 2015 tail."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import math

import numpy as np

import boot
import budget48_study as b
import conditional48_study as pooler
import portable48_fit as fit
import precision48_study as old
import taltech
import transfer48_method as rule

SEEDS = dict(fresh=20280911,confirm=20280921)
TAIL = dict(fresh=20280931,confirm=20280941)
LOCK = {
    'src/transfer48_method.py':'eea1d9ea20bdd01b2ff8abdec8aac6450cb995cbf59dfeb91651a0dae94cdf8a',
    'validation/TRANSFER48_PLAN.md':'f5b0e39c5b20e474c54da3864f1cf5657783116ca35abb8d03e255103b300c96'
}


def verify():
    old.verify()
    for path,digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path,digest)


def write(name,rows):
    rule.OUT.mkdir(exist_ok=True,parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def rare(sample):
    ids = []
    for j in range(48):
        boards,_,stops = fit.draw15(TAIL[sample]*100+j,250000)
        ids.append(boards[stops[.5]==48,:24].copy())
    ids = np.concatenate(ids)
    frame = fit.source.pairs('XMC2015').mean(1)
    bank = intervals(frame,ids,TAIL[sample],.5,np.full(len(ids),48))
    return score(bank,'XMC2015',sample,.5,48,np.ones(len(ids),bool))


def intervals(frame,boards,seed,t,stops):
    total = len(frame)
    n = rule.prev.prefix(total,t)
    y = frame[boards[:,:n]]
    med = np.median(y,1)
    sd = y.std(1,ddof=1)
    noise = (y*(100-y)).mean(1)/n
    rng = np.random.default_rng([seed,total,n,901])
    # Nested draws. Given a full board score, random address/pair draws are Bernoulli.
    counts = np.zeros_like(y,dtype=np.int32)
    mean = {}
    last = 0
    for m in (40,256,512,640):
        counts += rng.binomial(m-last,y/100).astype(np.int32)
        mean[m] = counts.sum(1)*100/(n*m)
        last = m
    def raw(m):
        return rule.prev.stabilized(n,total,mean[m],med,sd,noise/m)
    def triple(c,w):
        e = c-frame.mean()
        if np.any(w<=0):
            raise ValueError('Review degenerate intervals before pooling.')
        return np.stack([e,e-w,e+w])
    fixed = triple(*raw(512))
    staged = np.where(stops==24,fixed,triple(*raw(40)))
    params = [rule.parameters(total,t,k) for k in (24,36,48)]
    m,shift,mult = np.asarray(params).T[:,(stops-24)//12]
    c,w = (np.where(m==256,x,z) for x,z in zip(raw(256),raw(640)))
    return dict(staged=staged,stable512=fixed,draws=triple(c,w),shift=triple(c+shift,w),
                shared=triple(c+shift,w*mult))


def score(bank,panel,sample,t,stop,mask):
    rows = []
    for method,trip in bank.items():
        label = dict(sample=sample,panel=panel,target=t,stop=stop,method=method)
        rows.append(dict(**label,**b.previous.stats(trip,bank['staged'],mask),invalid=0,
                         exceed_pct=100*(abs(trip[0,mask])>t).mean()))
    return rows


def save_rare(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = [row for group in pool.map(rare,TAIL) for row in group]
    rows += pooler.aggregate(rows)
    for row in rows:
        row['proposed'] = 24000000 if row['sample']=='pooled' else 12000000
    write('rare',rows)

def disjoint(panel,block,boards,cols):
    meta = boot.metadata(panel)
    with np.load(boot.DATA/(panel.lower()+'.npz')) as data:
        names = data['windows'].tolist()
        counts = data['counts'].astype(float)*100/meta['bits']
    if set(meta['windows'][block]) & set(meta['windows']['no_first']):
        raise ValueError('Overlapping acquisition windows.')
    if not np.allclose(counts[:,names.index('no_first')],fit.source.pairs(panel),atol=1e-12,rtol=0):
        raise ValueError('Pair or board order changed.')
    pairs = counts[:,names.index(block)]
    x = pairs[:,boot.TRIPLE_PAIRS].mean(2)[boards,cols]
    stops = {t:np.full(len(x),48,dtype=np.int16) for t in rule.prev.PREFIX}
    for n in (36,24):
        se = x[:,:n].std(1,ddof=1)/math.sqrt(n)
        for t in stops:
            stops[t][se<=t] = n
            for i in np.flatnonzero(abs(se-t)<1e-11):
                stops[t][i] = b.relative.observe(x[i].tolist(),t).boards
    return pairs.mean(1),stops


def batch(job):
    p,sample,j,block = job
    seed = SEEDS[sample]*100+j
    size = 200000 if block else 250000
    if p=='XMC2015':
        boards,cols,stops = fit.draw15(seed,size)
    else:
        boards,cols = b.draw(p,seed,size)
        stops = b.stopping(p,boards,cols)
    frame = fit.source.pairs(p).mean(1)
    if block:
        frame,stops = disjoint(p,block,boards,cols)
    prices,rows = [],[]
    panel = f'{p}_{block}' if block else p
    if p=='XMC2016' and not block:
        # Match the fixed46 random assignment stream for the cost comparison.
        masks = b.table(p,7)[2]
        selected = b.rng(p,seed,107).integers(len(masks),size=boards.shape,dtype=np.int16)
        fixed = np.zeros_like(boards[:1250])
        fixed[:,:46] = masks[selected[:1250,:46]]
    for t,ns in stops.items():
        bank = intervals(frame,boards,seed,t,ns)
        if block:
            bank = {k:bank[k] for k in ('staged','shared')}
        for stop,mask in old.strata(ns):
            rows.extend(score(bank,panel,j,t,stop,mask))
        if p=='XMC2016' and not block:
            base = b.baseline(p,cols[:1250],ns[:1250])
            extra = np.zeros_like(base)
            extra[:,:rule.prev.prefix(len(frame),t)] = 511
            for name in ('fixed46','staged','shared'):
                cost = b.charge(p,base,fixed if name=='fixed46' else extra)
                prices.append(dict(sample=j,panel=p,target=t,stop='all',method=name,**cost))
    return sample,rows,prices


def merge(parts,cost=False):
    combined = []
    for sample,rows in parts.items():
        for row in pooler.aggregate(rows,cost):
            combined.append(dict(row,sample=sample))
    return combined+pooler.aggregate(combined,cost)


def run(workers,windows=False):
    blocks = ('block_04','block_08','block_11') if windows else (None,)
    jobs = [(p,s,j,w) for p in ('XMC2016','XMC2015') for s in SEEDS
            for w in blocks for j in (range(1) if windows else range(4))]
    results,cost = defaultdict(list),defaultdict(list)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job,(sample,rows,prices) in zip(jobs,pool.map(batch,jobs)):
            print(*job,'done',flush=True)
            results[sample].extend(rows)
            cost[sample].extend(prices)
    write('windows' if windows else 'xmc',merge(results))
    if not windows:
        write('cost',merge(cost,True))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('main','rare','windows'))
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    if args.mode=='rare':
        save_rare(args.workers)
    else:
        run(args.workers,args.mode=='windows')
