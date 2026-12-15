"""Sensitivity at 72 boards x 2 dates, keeping each day's workload at 16 boards."""
from itertools import permutations, combinations
from math import sqrt
import numpy as np

def cycles():
    """All undirected Hamiltonian cycles of K9, represented by edge indices."""
    ix=np.zeros((9,9),int)
    for p,(i,j) in enumerate(combinations(range(9),2)):
        ix[i,j]=ix[j,i]=p
    paths=np.array([(0,*p) for p in permutations(range(1,9)) if p[0]<p[-1]])
    return ix[paths,np.roll(paths,-1,axis=1)]

def probabilities(c):
    q=np.zeros((len(c),36))
    np.put_along_axis(q,c,1/9,axis=1)
    return q

def daily_risk(x,c):
    """Marginally uniform pairs, eight independent 9-vertex cycles, random board order."""
    N,n=len(x),72
    w=probabilities(c)
    board=x.mean(axis=1,keepdims=True)-x.mean()
    date=x.mean(axis=0,keepdims=True)-x.mean()
    resid=x-x.mean()-board-date
    common=np.mean((w@date.T)**2)/8
    residual_schedule=np.mean((w@resid.T)**2)/8
    device=(N-n)/(n*(N-1))*np.mean(board**2)
    interaction=N/(n*(N-1))*np.mean(resid**2)-residual_schedule/(N-1)
    return [float(v) for v in (device,common,interaction)]

def daily_simulation(x,c,reps=50000,seed=20261216):
    rng=np.random.default_rng(seed)
    err=[]
    for start in range(0,reps,1024):
        b=min(1024,reps-start)
        boards=rng.random((b,len(x))).argsort(axis=1)[:,:72]
        cols=c[rng.integers(len(c),size=(b,8))].reshape(b,72)
        err.append(x[boards,cols].mean(axis=1)-x.mean())
    return np.concatenate(err)

def matched(x,reps,seed):
    c=cycles()
    v=daily_risk(x,c)
    e=daily_simulation(x,c,reps,seed)
    return {'design':'daily_cycles','boards':72,'dates_per_board':2,'days':9,'boards_per_day':16,
            'unique_cycles':len(c),'cycles_per_draw':8,'seed':seed,'replications':reps,
            'board_var_pp2':v[0],'date_var_pp2':v[1],'interaction_var_pp2':v[2],
            'rmse_pp':sqrt(sum(v)),'mc_rmse_pp':float(np.sqrt(np.mean(e**2))),
            'mc_p95_abs_error_pp':float(np.quantile(np.abs(e),.95))}
