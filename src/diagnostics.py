"""Equal-panel-size check and an independent algebraic verification of cycle gains."""
from itertools import combinations
import csv
import numpy as np
from analyze import ROOT,write_table
from replicate import all_panels,xmc
from design import all_scores, REPEATS, PLANS

def decompose(panel):
    y=panel[:,*np.triu_indices(9,1)]
    H=np.zeros((36,9))
    for j,p in enumerate(combinations(range(9),2)):H[j,list(p)]=1
    u=y.mean(axis=0)-y.mean()
    e=y-y.mean(axis=1,keepdims=True)-u
    proj=np.eye(36)-H@np.linalg.solve(H.T@H,H.T)
    c=float(np.mean((u@proj)**2));h=float(np.mean((e@proj)**2))
    return dict(shared_pair_var_pp2=float(np.mean(u**2)),nonadditive_pair_pp2=c,
      nonadditive_interaction_pp2=h,nonadditive_share_pct=100*c/np.mean(u**2),
      mse_gain_pp2=(c-h/(len(panel)-1))/72)

def same_size(panel,reps=1000):
    rng=np.random.default_rng(20261216)
    sample=rng.random((reps,len(panel))).argsort(axis=1)[:,:84]
    risks={d:[] for d in PLANS}
    for k in REPEATS:
        _,x=all_scores(panel,k)
        a=x.mean(axis=1)
        eps=x-a[:,None]
        n=144//k
        f=(84-n)/(83*n)
        b=a[sample].var(axis=1)
        t=np.vstack([eps[idx].mean(axis=1) for idx in np.array_split(sample,20)]).var(axis=1)
        e=np.mean(eps**2,axis=1)[sample].mean(axis=1)-t
        risks['balanced'].append(f*b+84/(83*n)*e)
        risks['shared'].append(f*b+t+f*e)
        risks['independent'].append(f*b+(e+t)/n)
    for d in PLANS:
        for ix,k in enumerate(REPEATS):
            yield dict(design=d,boards=144//k,k=k,wins=int((np.argmin(risks[d],axis=0)==ix).sum()),draws=reps)

def run():
    with (ROOT/'results/replication.csv').open(newline='') as f:
        z={(r['cohort'],r['window']):r for r in csv.DictReader(f)}
    rows=[]
    for co,w,p in all_panels():
        r=z[co,w]
        pieces=decompose(p)
        expected=float(r['cycles_72_pp'])**2-float(r['balanced_72_pp'])**2
        if abs(expected-pieces['mse_gain_pp2'])>1e-12:raise ArithmeticError('cycle risk discrepancy')
        rows.append(dict(cohort=co,window=w,**pieces))
    write_table(ROOT/'results/pair_effect.csv',rows)
    q=[dict(year=y,**r) for y in (2015,2016) for r in same_size(xmc(y))]
    write_table(ROOT/'results/equal_N.csv',q)
    print([r for r in q if r['wins']])
if __name__=='__main__':run()
