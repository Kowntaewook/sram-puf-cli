"""Secondary replays after observing transfer failures."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np

import boot
import taltech
import transfer48_followup as alt
import transfer48_study as study
import transfer48_uno as uno

SEEDS = dict(fresh=20281011,confirm=20281021)
POSITIONS = np.array([[i,*pair] for i,block in enumerate(alt.BLOCKS)
                      for pair in combinations(block,2)]).T
PAIR_INDEX = np.zeros((9,9),int)
PAIR_INDEX[tuple(uno.PAIRS.T)] = PAIR_INDEX[tuple(uno.PAIRS[:,::-1].T)] = np.arange(36)
GROUPS = [np.flatnonzero(PAIR_INDEX[POSITIONS[1],POSITIONS[2]]==j) for j in range(36)]
COLUMNS = np.array([np.pad(g,(0,3-len(g)),constant_values=-1) for g in GROUPS])


def verify():
    study.verify()
    # Since 43e6099 the scalar reader also rejects a zero half-width, as the replay does.
    taltech.check_hash(boot.ROOT/'src/transfer48_followup.py',
                       'd62a2cd30b6b2a32c552c95ed5de3ccdb4a12466d76e1ac6738851a43254b054')
    taltech.check_hash(boot.ROOT/'validation/TRANSFER48_FOLLOWUP.md',
                       'c35d06bdd44078673690c7ad5488a69e9f1560e44380865cc2509b20e053c2af')


def window(job):
    p,block,sample = job
    seed = SEEDS[sample]
    if p=='XMC2015':
        boards,cols,_ = study.fit.draw15(seed,400000)
    else:
        boards,cols = study.b.draw(p,seed,400000)
    frame,stops = study.disjoint(p,block,boards,cols)
    rows = []
    for t,ns in stops.items():
        bank = study.intervals(frame,boards,seed,t,ns)
        n = alt.main.prev.prefix(len(frame),t)
        y = frame[boards[:,:n]]
        rng = np.random.default_rng([seed,len(frame),n,905])
        observed = rng.binomial(alt.SHORT_BITS,y/100).mean(1)*100/alt.SHORT_BITS
        noise = (y*(100-y)).mean(1)/(n*alt.SHORT_BITS)
        c,w = alt.nearby(len(frame),t,ns,observed,np.median(y,1),y.std(1,ddof=1),noise)
        e = c-frame.mean()
        bank = dict(staged=bank['staged'],shared=bank['shared'],nearby=np.stack([e,e-w,e+w]))
        for stop,mask in study.old.strata(ns):
            rows.extend(study.score(bank,p+'_'+block,sample,t,stop,mask))
    return rows


def blind(v,seed,count):
    rng = np.random.default_rng([seed,10,903])
    bits = np.random.default_rng([seed,10,904])
    i,j,k = POSITIONS
    parts = []
    for off in range(0,count,5000):
        n = min(count-off,5000)
        boards = rng.permuted(np.broadcast_to(np.arange(10),(n,10)),axis=1)
        levels = rng.permuted(np.broadcast_to(np.arange(9),(n,9)),axis=1)
        a = v[boards[:,i],PAIR_INDEX[levels[:,j],levels[:,k]]]
        y = a[:,COLUMNS]
        low = (COLUMNS>=0)&(y<=alt.THRESHOLD)
        high = (COLUMNS>=0)&~low
        size = low.sum(2)
        means = (y*low).sum(2)/np.maximum(1,size)
        sampled = bits.binomial(alt.PAIR_BITS,means/100).mean(1)*100/alt.PAIR_BITS
        noise = (means*(100-means)).mean(1)/(36*alt.PAIR_BITS)
        residual = y-means[:,:,None]
        spread = np.sqrt(((residual**2)*low).sum((1,2))/np.maximum(1,size.sum(1)))
        flags = high.sum((1,2))
        excess = (residual*high).sum((1,2))/np.maximum(1,flags)
        center,half = alt.blind_bounds(sampled,noise,spread,(flags>0).astype(int),excess)
        half[size.min(1)==0] = 0
        parts.append(np.array([center-v.mean(),half,np.full(n,47)]))
    return np.concatenate(parts,axis=1)


def thermal(job):
    tag,v,levels = job
    runs = {}
    for sample,seed in SEEDS.items():
        original = uno.distinct(v,seed,300000)
        screen = uno.screened(uno.permute(v,np.argsort(levels)),seed,300000)
        runs[sample] = dict(distinct=original,screen=screen,blind=blind(v,seed,300000))
    pooled = {k:np.concatenate([r[k] for r in runs.values()],axis=1) for k in runs['fresh']}
    return [dict(sample=s,panel=tag,method=name,**uno.old.metrics(trip,bank['distinct']))
            for s,bank in [*runs.items(),('pooled',pooled)] for name,trip in bank.items()]


def run(path,workers):
    verify()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        if path:
            rows = [r for group in pool.map(thermal,uno.frames(path)) for r in group]
            study.write('blind',rows)
        else:
            jobs = [(panel,'block_'+index,sample) for panel in ('XMC2016','XMC2015')
                    for index in ('04','08','11') for sample in SEEDS]
            rows = [r for group in pool.map(window,jobs) for r in group]
            study.write('nearby',rows+study.pooler.aggregate(rows))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,help='Run the UNO follow-up instead of XMC.')
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    run(args.archive,args.workers)
