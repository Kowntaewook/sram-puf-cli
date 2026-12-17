"""Exploratory sensitivity analysis after the primary 48-board evaluation."""
from concurrent.futures import ProcessPoolExecutor
import math
import sys
from tempfile import TemporaryDirectory

import numpy as np

import budget48_rare as path
import budget48_report as report
import budget48_study as b
import interval_study as prior
import taltech

TEST = {'fresh':20270711,'confirm':20270721}


def eligible(n,k,rule):
    return rule=='cf' and .9**n+.1*n*.9**(n-1)<=.05 and math.comb(k,2)>=18


def select():
    screen = b.read('screen')
    for r in screen:
        if not eligible(r['n'],r['k'],r['rule']):
            r['near'] = 0
    rows = b.selection(screen,b.read('grid_cost'),b.read('alternatives'))
    return [r for r in rows if r['design']=='grid']


def panel_test(job):
    p,v,truth = job
    group = prior.policy.PANELS[p]
    row, = [r for r in select() if r['held']==group]
    n,k,rule = row['n'],row['k'],row['rule']
    data,ns,rows,costs = [],[],[],[]
    for sample,seed in TEST.items():
        boards,cols = b.draw(p,seed,300000)
        stops = b.stopping(p,boards,cols)
        estimate,masks = b.fixed(p,boards,seed,n,k,truth)
        data.append(estimate(rule))
        ns.append(stops)
        rows.extend(report.summarize(sample,p,{'sensitivity':data[-1]},stops))
        for t,x in stops.items():
            old = b.baseline(p,cols[:5000],x[:5000])
            costs.append(dict(panel=p,sample=sample,target=t,method='sensitivity',
                              **b.charge(p,old,masks[:5000])))
        del boards,cols,estimate,masks
    rows.extend(report.summarize('pooled',p,{'sensitivity':np.concatenate(data,axis=1)},
                                 {t:np.concatenate([part[t] for part in ns]) for t in prior.TARGETS}))
    print(p,flush=True)
    return rows,costs


def rare_extra(workers):
    with TemporaryDirectory() as tmp:
        exe = path.build(tmp,only48=True)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            records = np.concatenate(list(pool.map(path.paths,[(exe,2027050100+j,80000000)
                                                               for j in range(16)])))
    boards,cols = path.complete(records,20270731)
    if not np.all(records[:,1]==48) or len(records)!=41211:
        raise ValueError('추가 확인의 48대 경로와 다릅니다.')
    base = b.baseline('STM32',cols[:5000],records[:5000,1])
    truth = path.rare.grid()[2]
    rows = []
    for size in (8,12):
        trip,mask = b.reserve('STM32',boards,20270731,size,truth)
        rows.append(dict(sample='additional',panel='STM32',target=.4,stop=48,method=f'reserve_{size}',
                         **report.score(trip,slice(None)),**b.charge('STM32',base,mask[:5000])))
    b.write('rare_check',rows)


if __name__=='__main__':
    report.verify()
    workers = int(sys.argv[1]) if len(sys.argv)>1 else 4
    if '--rare' in sys.argv:
        rare_extra(workers)
    else:
        if select()!=b.read('sensitivity_choice'):
            raise ValueError('추가 확인의 고정 후보와 다릅니다.')
        with ProcessPoolExecutor(max_workers=workers) as pool:
            items = list(pool.map(panel_test,prior.panels()))
        b.write('sensitivity',[row for rows,_ in items for row in rows])
        b.write('sensitivity_cost',[row for _,costs in items for row in costs])
