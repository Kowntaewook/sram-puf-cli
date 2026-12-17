"""Temperature order, single-board swaps and physical record accounting."""
import argparse
from pathlib import Path

import numpy as np

import taltech
import precision48_uno as old
import transfer48_method as rule
import transfer48_study as study

COUNT = 500000
BATCH = 10000
PAIRS = old.PAIRS
MASK = old.WARM_MASKS
CONTROL = np.array([rule.control(i,j) for i,j in rule.prev.WARM])


def permute(v,order):
    columns = [old.boot.PAIRS.index(tuple(sorted((order[i],order[j])))) for i,j in PAIRS]
    return v[:,columns]


def frames(path):
    for name,v,levels in old.grids(path):
        yield name,v,levels
        if name=='Temperature':
            # This diagnostic index never enters the acquisition policy.
            board = old.diagnosis(v,levels)[0]
            for rank in range(9):
                if rank==1:
                    continue
                order = list(range(9))
                order[1],order[rank] = order[rank],1
                moved = v.copy()
                moved[board] = permute(v[board:board+1],order)[0]
                yield f'OneBoard{rank+1}',moved,levels
                if rank==6:
                    yield 'StaleLabels',permute(v,order),levels


def select(v):
    candidates = rule.shortlist(v[:,0])
    third = v[candidates][:,[1,8]]
    chosen = rule.select(v[:,0],third)
    masks = np.full(10,3,dtype=np.int16)
    masks[candidates] = 7
    masks[chosen] = 511
    return chosen,masks


def combine(full,y):
    center = (full+9*y.mean((1,2)))/10
    first = (1-5/9)*y.mean(2).var(1,ddof=1)/5
    second = (1-2/21)*y.var(2,ddof=1).mean(1)/18
    denom = first**2/4+second**2/5
    df = np.divide((first+second)**2,denom,out=np.zeros_like(first),where=denom>0)
    q = np.array(list(rule.T.values()))[np.ceil(df).astype(int).clip(4,9)-4]
    return center,.9*np.sqrt(first+second)*q


def screened(v,seed,count):
    chosen,masks = select(v)
    complete = v[chosen].mean()
    remaining = np.delete(np.arange(10),chosen)
    bank = old.table(v)-CONTROL
    rng = np.random.default_rng([seed,10,5,902])
    pieces = []
    for off in range(0,count,BATCH):
        n = min(BATCH,count-off)
        slots = rng.permuted(np.broadcast_to(remaining,(n,9)),axis=1)[:,:5]
        a = rng.integers(21,size=slots.shape)
        b = rng.integers(20,size=slots.shape)
        b += b>=a
        y = bank[slots[:,:,None],np.stack((a,b),axis=-1)]
        center,half = combine(complete,y)
        union = np.broadcast_to(masks,(n,10)).copy()
        union[np.arange(n)[:,None],slots] |= MASK[a] | MASK[b]
        pieces.append(np.array([center-v.mean(),half,old.b.COUNT[union].sum(1)]))
    return np.concatenate(pieces,axis=1)


def distinct(v,seed,count):
    rng = np.random.default_rng([seed,10,5,806])
    bank = old.table(v)
    pieces = []
    for off in range(0,count,old.uno.BATCH):
        center,half,reads = old.thermal(bank,rng,min(old.uno.BATCH,count-off),True)
        pieces.append(np.array([center-v.mean(),half,reads]))
    return np.concatenate(pieces,axis=1)


def expose(v,levels):
    """Recover which draws included the anomalous record on the moved board."""
    board,affected,_ = old.diagnosis(v,levels)
    candidate, = set(PAIRS[affected][0]).intersection(*map(set,PAIRS[affected]))
    runs,groups = [],[]
    for seed in study.old.FOLLOW.values():
        runs.append(distinct(v,seed,300000))
        rng = np.random.default_rng([seed,10,5,806])
        for _ in range(300000//old.uno.BATCH):
            n = old.uno.BATCH
            repeat = rng.permuted(np.broadcast_to(old.SLOTS,(n,10)),axis=1)[:,:5]
            a = rng.integers(21,size=(n,10))
            b = rng.integers(20,size=(n,5))
            b += b>=a[np.arange(n)[:,None],repeat]
            x = (MASK[a[:,board]]>>candidate)&1
            x += (((MASK[b]>>candidate)&1)*(repeat==board)).sum(1)
            groups.append(x)
    trip = np.concatenate(runs,axis=1)
    groups = np.concatenate(groups)
    result = []
    for k in ('all',0,1,2):
        part = trip if k=='all' else trip[:,groups==k]
        result.append(dict(exposures=k,**old.metrics(part,part)))
    baseline, = [r for r in taltech.read_csv(rule.prev.OUT/'follow_uno.csv')
                 if (r['panel'],r['sample'],r['method'])==('Swap2and7','pooled','distinct')]
    if int(baseline['hits'])!=result[0]['hits']:
        raise ValueError('Historical pair replay changed.')
    return result


def run(path):
    study.verify()
    rows = []
    for tag,v,levels in frames(path):
        if tag=='Swap2and7':
            study.write('exposure',expose(v,levels))
        sorted_v = permute(v,np.argsort(levels))
        runs = {}
        for sample,seed in study.SEEDS.items():
            raw = distinct(v,seed,COUNT)
            sorted_old = raw if np.array_equal(v,sorted_v) else distinct(sorted_v,seed,COUNT)
            runs[sample] = dict(distinct=raw,sorted=sorted_old,screen=screened(sorted_v,seed,COUNT))
        pooled = {k:np.concatenate([r[k] for r in runs.values()],axis=1) for k in runs['fresh']}
        for sample,bank in [*runs.items(),('pooled',pooled)]:
            for method,trip in bank.items():
                rows.append(dict(sample=sample,panel=tag,method=method,
                                 **old.metrics(trip,bank['distinct'])))
        print(tag,'done',flush=True)
    study.write('uno',rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    run(parser.parse_args().archive)
