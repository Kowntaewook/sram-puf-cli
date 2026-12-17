"""Exploratory transport check of STM32's unchanged 8- and 12-pair protocols."""
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np

import budget48_report as report
import budget48_study as b
import interval_study as prior


def evaluate(job):
    p,_,truth = job
    rows,prices,parts,stops = [],[],[],[]
    for sample,(seed,count) in b.TEST.items():
        boards,cols = b.draw(p,seed,count)
        ns = b.stopping(p,boards,cols)
        bank = {}
        for size in (report.chosen(.2)[0],12):
            method = f'reserve_{size}'
            bank[method],extra = b.reserve(p,boards,seed,size,truth)
            for t,n in ns.items():
                old = b.baseline(p,cols[:5000],n[:5000])
                prices.append(dict(sample=sample,panel=p,target=t,mode='adaptive',method=method,
                                   **b.charge(p,old,extra[:5000])))
        rows.extend(report.summarize(sample,p,bank,ns))
        parts.append(bank)
        stops.append(ns)
    pooled = {m:np.concatenate([part[m] for part in parts],axis=1) for m in parts[0]}
    rows.extend(report.summarize('pooled',p,pooled,{t:np.concatenate([s[t] for s in stops]) for t in prior.TARGETS}))
    return rows,prices


if __name__=='__main__':
    report.verify()
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 3) as pool:
        result = list(pool.map(evaluate,prior.panels()))
    for name,rows in [('coverage',[r for part,_ in result for r in part]),
                      ('cost',[r for _,part in result for r in part])]:
        key = lambda r:(r['sample'],r['method'],r['target'],str(r.get('stop')))
        old = sorted((r for r in b.read(name) if r['method'].startswith('reserve_')),key=key)
        if sorted((r for r in rows if r['panel']=='STM32'),key=key)!=old:
            raise ValueError('기존 STM32의 배정이나 결과가 달라졌습니다.')
        b.write('transfer' if name=='coverage' else 'transfer_cost',rows)
