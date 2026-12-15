"""Enumeration of implementable measurement designs under KRW and readout caps."""
import json
from itertools import combinations
from math import ceil, sqrt, isfinite
from functools import lru_cache
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
# All block sizes that fit 9 occasions. Multiples are simple repetitions.
MIN_B={2:36,3:12,4:18,5:18,6:12,7:36,8:9,9:1}
def basic(k):
    if k==9:return [tuple(range(9))]
    if k==8:return list(combinations(range(9),8))
    if k==2:return list(combinations(range(9),2))
    if k==3:
        return ([tuple(3*x+(m*x+b)%3 for x in range(3)) for m in range(3) for b in range(3)]+
                [tuple(3*x+y for y in range(3)) for x in range(3)])
    if k==4:
        return [tuple(sorted((t+j)%9 for t in b)) for j in range(9) for b in ((0,1,2,4),(0,1,4,6))]
    if k in (5,6,7):return [tuple(sorted(set(range(9))-set(b))) for b in basic(9-k)]
    raise ValueError(k)

@lru_cache(None)
def library(chip):
    from analyze import read_panel
    from replicate import xmc
    from design import all_scores, exact_variances
    p=read_panel(ROOT/'data')[0] if chip=='STM32' else xmc(int(chip[-4:]))
    rows=[]
    for k in range(2,10):
        _,x=all_scores(p,k)
        for n in range(1,144//k+1):
            for d,parts in exact_variances(x,n).items():
                if k==9 and d!='shared':continue
                if d=='balanced' and n%MIN_B[k]:continue
                rows.append(dict(chip=chip,boards=n,k=k,reads=n*k,design=d,
                                 rmse_pp=sqrt(sum(parts))))
    return rows

def assumptions():
    return json.loads((ROOT/'cost_inputs.json').read_text())

def price(r,p):
    n,k,d=r['boards'],r['k'],r['design']
    new=max(0,n-p['owned_boards'])
    if r['chip']=='STM32':
        unit=p['stm_five_plus'] if new>=5 else p['stm_one']
        # Same dates need k sessions. Reserve all 9 slots for all other schedules.
        days=k if d=='shared' else 9
        physical=r['reads']
        runtime=physical*p['stm_seconds']/3600
    else:
        unit=p['xmc_one']
        # Every chip follows the entire reference acquisition (101 power cycles).
        # The analysis cap limits retained records, not executed power cycles.
        physical=101*n
        per_board=p['xmc_seconds']*101/3600
        runtime=n*per_board
        cap=int(p['xmc_hours_per_day']/per_board)
        if cap<1: raise ValueError('XMC operating day must fit at least one complete series')
        days=ceil(n/cap)
    labor=p['monthly_reference']/(p['days_per_month']*p['participation']*p['hours_per_day'])
    parts=(unit*new, runtime*p['staff_fraction']*labor, days*p['setup_min']/60*labor,
           runtime*p['equipment_per_hour'],p['fixed_overhead'])
    return dict(**r,physical_cycles=physical,reserved_days=days,rig_hours=runtime,new_boards=new,
                hardware_krw=parts[0],read_labor_krw=parts[1],setup_krw=parts[2],
                equipment_krw=parts[3],overhead_krw=parts[4],cost_krw=ceil(sum(parts)-1e-8))

def feasible(row,budget,exact):
    return row['cost_krw']<=budget and (row['reads']==144 or not exact)

def solve(rows,budget,exact=False):
    return min((r for r in rows if feasible(r,budget,exact)),
               key=lambda r:(r['rmse_pp'],r['cost_krw'],r['boards'],r['design']),default=None)
def curve(rows):
    best=float('inf')
    for r in sorted(rows,key=lambda a:(a['cost_krw'],a['rmse_pp'])):
        if r['rmse_pp']<best:
            best=r['rmse_pp'];yield r

def validate(p):
    if not all(isinstance(t,(int,float)) and isfinite(t) and t>=0 for t in p.values()):
        raise ValueError('All cost inputs must be finite and nonnegative')
    if min(p[x] for x in ('participation','days_per_month','hours_per_day','stm_seconds','xmc_seconds','xmc_hours_per_day'))<=0 or p['participation']>1 or p['staff_fraction']>1 or int(p['owned_boards'])!=p['owned_boards']:
        raise ValueError('Invalid fraction, length or number of boards')

def export():
    from analyze import write_table
    base=assumptions()
    variants={'base':{},'owned_84':{'owned_boards':84},'setup_0':{'setup_min':0},
              'setup_120':{'setup_min':120},'manual':{'staff_fraction':1},
              'unattended':{'staff_fraction':0},'rig_10000':{'equipment_per_hour':10000},
              'board_minus20':{key:base[key]*.8 for key in ('stm_one','stm_five_plus','xmc_one')},
              'board_plus20':{key:base[key]*1.2 for key in ('stm_one','stm_five_plus','xmc_one')}}
    main=[];sensitivity=[];frontier=[];allrows=[]
    for chip in ('STM32','XMC2015','XMC2016'):
        for case,change in variants.items():
            p={**base,**change};validate(p)
            rows=[price(r,p) for r in library(chip)]
            if case=='base':
                allrows+=rows
                frontier+=list(curve(rows))
            for exact in (True,False):
                for budget in [500000,750000,1000000,1250000,1500000,2000000,2500000,3000000,3500000]:
                    winner=solve(rows,budget,exact)
                    r=dict(scenario=case,budget_krw=budget,exact_144=exact,feasible=bool(winner),
                           **(winner or {s:chip if s=='chip' else '' for s in rows[0]}))
                    sensitivity.append(r)
                    if case=='base':main.append(r)
    for name,rows in [('cost_winners',main),('cost_cases',sensitivity),('cost_candidates',allrows),
                      ('cost_frontier',frontier)]:
        write_table(ROOT/'results'/(name+'.csv'),rows)
    write_table(ROOT/'results'/'base_blocks.csv',[dict(k=k,min_boards=MIN_B[k],slot=i+1,
        positions=' '.join(str(t+1) for t in b)) for k in MIN_B for i,b in enumerate(basic(k))])

if __name__=='__main__':
    export()
