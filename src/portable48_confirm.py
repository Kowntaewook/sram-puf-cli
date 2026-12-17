"""Confirm the locked lower-cost schedule without reading the screening outcomes."""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

import boot
import budget48_study as b
import conditional48_study as old
import portable48_budget as budget
import portable48_fit as fit
import portable48_followup as follow
import portable48_rules as rules
import portable48_study as study
import portable48_sweeps as sweeps
import portable48_uno as uno
import taltech

TESTS = dict(fresh=20280211,confirm=20280221)


def verify():
    follow.verify()
    taltech.check_hash(boot.ROOT/'src/portable48_budget.py',
                       'e112ace473fb8317d093034aea4e65880f52ce9afe35ab650eacf3ca02a30f91')
    taltech.check_hash(boot.ROOT/'validation/PORTABLE48_BUDGET.md',
                       '03259d4196cca03cbc31b69019cea4625fc58486fcf76ab943c6b5395515211f')


def one(job):
    p,s,records = job
    seed = TESTS[s]
    if records is None:
        boards,cols = b.draw(p,seed,study.COUNT)
        stops = b.stopping(p,boards,cols)
    else:
        seed += 30
        boards,cols = fit.source.rare.complete(records,seed)
        stops = {.2:records[:,1]}
    total = len(fit.source.pairs(p))
    def keep(panel,frame,seed,boards,bank,requests):
        follow.extend(panel,frame,seed,boards,bank,requests)
        names = {'fixed46',rules.route(total,p=='STM32')}
        names.update(budget.choose(total,t,p=='STM32') for t in stops)
        for name in set(bank)-names:
            del bank[name],requests[name]
    parts = study.compare(p,s,boards,cols,stops,seed,keep)
    return [[r for r in rows if (r['stop']!='all' or records is None) and r['method'] in
             ('fixed46',rules.route(total,p=='STM32'),budget.choose(total,r['target'],p=='STM32'))]
            for rows in parts]


def run(workers):
    tasks = [(p,s,None) for p in b.PANELS for s in TESTS]
    with TemporaryDirectory() as tmp:
        exe = fit.source.rare.build(tmp)
        for s,seed in TESTS.items():
            paths = fit.source.paths(exe,seed*100,study.ATTEMPTS,workers)
            tasks.append(('STM32',s,np.concatenate(paths)))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        parts = list(pool.map(one,tasks))
    for i,view in enumerate(('check','check_cost')):
        rows = []
        for subset,origin in [(parts[:-2],'regular'),(parts[-2:],'rare')]:
            data = [r for pair in subset for r in pair[i]]
            if not i and any(r['invalid'] for r in data):
                raise ValueError('Review degenerate trials.')
            for row in data+old.aggregate(data,bool(i)):
                p,t = row['panel'],row['target']
                if origin=='regular' and p=='STM32' and t==.2 and row['stop'] in ('early',24,36):
                    continue
                n = len(fit.source.pairs(p))
                rows.append(dict(origin=origin,primary=int(row['method']==rules.route(n,p=='STM32')),
                                 budget=int(row['method']==budget.choose(n,t,p=='STM32')),**row))
        fit.write(view,rows)


def pair_stats(y,n):
    r = y.shape[2]
    v = y.var(axis=2,ddof=1).mean(1)*(1-r/n)/(36*r)
    return y.mean((1,2)),rules.base.critical(36*(r-1))*np.sqrt(v)


def pair_sample(v,seed,r,sweep):
    n = len(v)
    choices = np.array(list(combinations(range(n),r)))
    rng = np.random.default_rng([seed,n,r,36])
    hits = invalid = 0
    width = squared = 0.
    truth = v.mean()
    for start in range(0,study.COUNT,uno.BATCH):
        size = min(uno.BATCH,study.COUNT-start)
        selected = choices[rng.integers(len(choices),size=(size,36))]
        y = v[selected,np.arange(36)[None,:,None]]
        center,half = pair_stats(y,n)
        if start==0:
            masks = np.zeros((size,n),dtype=np.int16)
            np.bitwise_or.at(masks,(np.arange(size)[:,None,None],selected),b.PAIR_MASK[None,:,None])
            cost = dict(cost_trials=size,peak=int((masks>0).sum(1).max()),
                        boards=float((masks>0).sum(1).mean()),
                        records=float(b.COUNT[masks].sum(1).mean()),
                        cycles=None if sweep else float(uno.LAST[masks].sum(1).mean()))
        hits += int(((abs(center-truth)<=half)&(half>0)).sum())
        invalid += int((half==0).sum())
        width += 2*half.sum()
        squared += ((center-truth)**2).sum()
    return dict(hits=hits,trials=study.COUNT,invalid=invalid,width_pp=width/study.COUNT,
                rmse_pp=math.sqrt(squared/study.COUNT),**cost)


def small_job(job):
    v,p,sweep,r = job
    if r<0:
        return uno.compare((v,1,-r,p,rules.PER_PAIR,TESTS,sweep))
    rows = {s:pair_sample(v,seed,r,sweep) for s,seed in TESTS.items()}
    return uno.pool_runs(dict(panel=p,total=len(v),truth_pct=v.mean(),
                              method='by_pair'+str(r),pairs=36*r),rows)


def small(path,workers):
    panels = [(f'UNO{len(v)}',v,[]) for v in uno.frames(path)]+list(sweeps.sweeps(path))
    jobs = [(v,p,bool(levels),r) for p,v,levels in panels for r in (-3,-4,2,3,4)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        fit.write('check_small',[r for group in pool.map(small_job,jobs) for r in group])


if __name__=='__main__':
    verify()
    workers = int(sys.argv[1]) if len(sys.argv)>1 else 3
    if len(sys.argv)>2:
        small(Path(sys.argv[2]),workers)
    else:
        run(workers)
