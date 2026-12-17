"""One fixed independent 8M-allocation check of all twelve XMC2016 stopping strata."""
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np

import budget48_study as b
import conditional48_study as old
import precision48_study as study

SEEDS = range(20280701,20280717)


def repeat(seed):
    panel = 'XMC2016'
    frame = study.fit.source.pairs(panel).mean(1)
    boards,cols = b.draw(panel,seed,study.COUNT)
    stops = b.stopping(panel,boards,cols)
    rows = []
    for n in sorted(set(study.rule.PREFIX.values())):
        bank = study.candidates(panel,seed,frame,boards,n,48 if n==24 else 32,True)
        for t,ns in stops.items():
            if study.rule.PREFIX[t]!=n:
                continue
            bank['staged'] = np.where(ns==24,bank['stable512'],bank['stable40'])
            for stop,mask in study.strata(ns):
                for method in ('lean','staged'):
                    trip = bank[method]
                    if np.any(trip[1]==trip[2]):
                        raise ValueError('Review degenerate intervals before pooling.')
                    rows.append(dict(sample=seed,panel=panel,target=t,stop=stop,method=method,
                                     **study.study.score_interval(trip,bank['lean'],mask),
                                     exceed_pct=100*(abs(trip[0,mask])>t).mean()))
    return rows


def run(workers):
    study.verify()
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for seed,part in zip(SEEDS,pool.map(repeat,SEEDS)):
            print(seed,'done',flush=True)
            rows.extend(part)
    study.write('repeat',rows+old.aggregate(rows))


if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 2)
