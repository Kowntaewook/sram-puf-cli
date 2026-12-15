"""Replicate the 144-read study in two XMC campaigns and multiple preselected windows."""
import json
import numpy as np
from math import sqrt
from pathlib import Path
from analyze import ROOT, read_panel, write_table
from design import PLANS, REPEATS, all_scores, exact_variances, simulate
from matched import cycles, daily_risk, daily_simulation
from reduce_xmc import BITLEN

def datasets(year):
    folder=ROOT/'data'/'xmc'
    meta=json.loads((folder/f'xmc{year}.json').read_text())
    with np.load(folder/f'xmc{year}.npz',allow_pickle=False) as z:
        counts=z['counts']
        full=z['full']
        names=list(z['windows'])
        assert counts.shape==(meta['boards'],13,36)
        assert np.all((counts>=0)&(counts<=BITLEN))
        assert np.isclose(z['all_count'].mean()*100/(5050*BITLEN),meta['all101_pct'])
    for label,d,nb in [(w,counts[:,i,:],BITLEN) for i,w in enumerate(names)]+[('raw_spread',full,1310720)]:
        panel=np.zeros((len(d),9,9))
        a,b=np.triu_indices(9,1)
        panel[:,a,b]=panel[:,b,a]=d.astype(float)*100/nb
        yield label,panel

def xmc(year):
    return next(datasets(year))[1]

def all_panels():
    yield 'STM32','calendar',read_panel(ROOT/'data')[0]
    for yr in [2015,2016]:
        for name,panel in datasets(yr):
            yield 'XMC'+str(yr),name,panel

def analyse(draws=50000):
    detail=[];main=[];mc=[]
    c=cycles()
    for cohort,w,p in all_panels():
        test=w in ('spread','calendar','no_first')
        profiles=p[:,*np.triu_indices(9,1)]
        mu=profiles.mean()
        base=dict(cohort=cohort,window=w,N=len(p),mean_disagreement_pct=mu)
        risks={d:{} for d in PLANS}
        for k in REPEATS:
            n=144//k
            groups,x=all_scores(p,k)
            assert abs(x.mean()-mu)<1e-10
            v=exact_variances(x,n)
            for idx,(d,vals) in enumerate(v.items()):
                r=sqrt(sum(vals));risks[d][n]=r
                detail.append(dict(**base,n=n,k=k,design=d,rmse_pp=r,
                             board_var_pp2=vals[0],date_var_pp2=vals[1],residual_var_pp2=vals[2]))
                if test and (k==2 or (w!='calendar' and w!='no_first')):
                    seed=20261216+10*k+idx
                    error=simulate(x,groups,n,d,draws,seed=seed)-mu
                    m=np.sqrt((error**2).mean())
                    mc.append(dict(**base,n=n,k=k,design=d,reps=draws,seed=seed,
                           exact_pp=r,mc_pp=m,rel_gap=abs(m/r-1)))
            if k==2:
                direction=v['shared'][1] - v['independent'][2]*n/(len(p)-1)
                assert np.isclose((risks['shared'][n]**2-risks['balanced'][n]**2),direction)
                assert np.isclose((risks['independent'][n]**2-risks['balanced'][n]**2)*n,direction)
        daily=sqrt(sum(daily_risk(profiles,c)))
        if test:
            e=daily_simulation(profiles,c,draws,seed=20261239);m=np.sqrt((e**2).mean())
            mc.append(dict(**base,n=72,k=2,design='daily_cycles',reps=draws,seed=20261239,
                       exact_pp=daily,mc_pp=m,rel_gap=abs(m/daily-1)))
        row=base.copy()
        for d in PLANS:
            row[d+'_best_n']=min(risks[d],key=risks[d].get)
            row[d+'_best_pp']=min(risks[d].values())
            row[d+'_72_pp']=risks[d][72]
        row.update(cycles_72_pp=daily,balanced_reduction_vs_cycles_pct=100*(1-risks['balanced'][72]/daily),
              balanced_gain_vs_shared_pp2=direction,first_vs_others_pct=p[:,0,1:].mean(),
              within_other_pct=p[:,1:,1:].sum()/(len(p)*8*7))
        main.append(row)
        if test:print(cohort,w,[(d,row[d+'_best_n'],round(row[d+'_best_pp'],7)) for d in PLANS],
                    'matched %',round(row['balanced_reduction_vs_cycles_pct'],6),flush=True)
    out=ROOT/'results'
    write_table(out/'replication.csv',main)
    write_table(out/'replication_details.csv',detail)
    write_table(out/'replication_mc.csv',mc)
    print(len(main),'windows. Max Monte Carlo gap:',max(a['rel_gap'] for a in mc))

if __name__=='__main__':analyse()
