"""Re-run all main and robustness analyses without a network connection."""
import csv, json, argparse
from itertools import combinations
from math import comb, sqrt
from pathlib import Path
import numpy as np
from matched import matched
from design import REPEATS, PLANS, BUDGET, all_scores, make_blocks, exact_variances, simulate, recommended

ROOT=Path(__file__).resolve().parents[1]
SEED=20261216

def read_panel(folder):
    meta=json.loads((folder/'audit.json').read_text())
    times=meta['dates']
    x=np.full((meta['boards'],len(times),len(times)),np.nan)
    with (folder/'pair_counts.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            b=int(row['board'][1:])-1
            i,j=times.index(row['date_a']),times.index(row['date_b'])
            total=int(row['total_bits'])
            bits=int(row['different_bits'])
            if (not 0<=b<len(x) or not i<j or not np.isnan(x[b,i,j]) or
                total!=meta['bits_per_readout'] or not 0<=bits<=total):
                raise ValueError('invalid or repeated distance row')
            x[b,i,j]=x[b,j,i]=100*bits/total
    for m in x:
        np.fill_diagonal(m,0.)
    if not np.isfinite(x).all():
        raise ValueError('missing pairs')
    return x,times

def write_table(path,rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def run(folder, out, reps):
    panel,times=read_panel(folder)
    out.mkdir(exist_ok=True,parents=True)
    N,T,_=panel.shape
    if (N,T)!=(84,9):
        raise ValueError('Expected 84 x 9 panel')
    profiles=panel[:,*np.triu_indices(T,1)]
    mu=profiles.mean()
    info={'boards':N,'dates':T,'target_disagreement_pct':float(mu),
          'target_agreement_pct':100-float(mu),
          'board_mean_sd_pp':float(profiles.mean(axis=1).std()),
          'date_pair_mean_sd_pp':float(profiles.mean(axis=0).std()),
          'budget':BUDGET,'draws_per_cell':reps,'seed':SEED}
    records,blocks=[],[]
    for k in REPEATS:
        n=BUDGET//k
        groups,scores=all_scores(panel,k)
        if abs(scores.mean()-mu)>1e-10:
            raise ArithmeticError('date-subset expectation disagrees with full panel')
        for ix,row in enumerate(make_blocks(k)):
            blocks.append(dict(boards=n,dates_per_board=k,slot=ix+1,
                               date_indices=' '.join(str(d+1) for d in row)))
        for j,(d,components) in enumerate(exact_variances(scores,n).items()):
            root=sqrt(sum(components))
            delta=simulate(scores,groups,n,d,reps,seed=SEED+10*k+j)-mu
            mc=float(np.sqrt(np.mean(delta**2)))
            a,b,c=components
            records.append(dict(boards=n,dates_per_board=k,design=d,rmse_pp=root,
                board_var_pp2=a,date_var_pp2=b,interaction_var_pp2=c,
                mc_rmse_pp=mc,mc_bias_pp=float(delta.mean()),
                mc_mae_pp=float(np.mean(np.abs(delta))),
                mc_p95_abs_error_pp=float(np.quantile(np.abs(delta),.95)),
                relative_mc_gap=abs(mc/root-1)))
            print(f'{n:2} x {k}  {d:12}  {root:.7f}   MC {mc:.7f}   p95 {np.quantile(abs(delta),.95):.6f}')
    write_table(out/'designs.csv',records)
    write_table(out/'schedules.csv',blocks)
    info['max_relative_mc_gap']=max(r['relative_mc_gap'] for r in records)
    changes=[]
    def scenario(label,x,plans=PLANS,repl=False):
        for d,(n,rmse) in recommended(x,REPEATS,plans=plans,replacement=repl).items():
            changes.append(dict(scenario=label,design=d,best_n=n,best_k=BUDGET//n,rmse_pp=rmse))
    scenario('baseline',panel)
    scenario('with_replacement',panel,repl=True)
    for b in range(N):
        scenario(f'omit_board_{b+1:03}',np.delete(panel,b,axis=0))
    for i,day in enumerate(times):
        small=np.delete(np.delete(panel,i,axis=1),i,axis=2)
        scenario('omit_date_'+day,small,plans=PLANS[:2])
    write_table(out/'sensitivity.csv',changes)
    sweep=[]
    for budget in [48,72,96,120,144,168,216,288]:
        for k in range(2,T+1):
            n,rem=divmod(budget,k)
            if n>N or rem:
                continue
            _,scores=all_scores(panel,k)
            vs=exact_variances(scores,n)
            for d in PLANS[:2]:
                sweep.append(dict(budget=budget,boards=n,dates_per_board=k,design=d,
                                  rmse_pp=sqrt(sum(vs[d]))))
    write_table(out/'budgets.csv',sweep)
    write_table(out/'date_pairs.csv',[
        dict(date_a=times[a],date_b=times[b],mean_disagreement_pct=float(panel[:,a,b].mean()))
        for a,b in combinations(range(T),2)])
    daily=matched(profiles,reps,SEED+23)
    (out/'matched.json').write_text(json.dumps(daily,indent=2)+'\n')
    print(json.dumps(daily,indent=2))
    print(json.dumps(info,indent=2))
    (out/'summary.json').write_text(json.dumps(info,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=ROOT/'data')
    p.add_argument('--out',type=Path,default=ROOT/'results')
    p.add_argument('--draws',type=int,default=50000)
    args=p.parse_args()
    run(args.data,args.out,args.draws)
