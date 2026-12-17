"""Offline comparisons, plans and interval calculations for transfer48."""
import argparse
from itertools import combinations
import json
from math import isfinite
from pathlib import Path
from random import Random
from statistics import fmean, median, stdev
import sys

import portable48 as display
import transfer48_followup as alt
import transfer48_method as rule

VIEWS = ('xmc','cost','rare','windows','nearby','uno','exposure','blind')
SHORT = (*display.SHORT,'exposures','invalid','max_records')


def report(a):
    rows = [{k:display.parse(v) for k,v in r.items()}
            for r in display.taltech.read_csv(rule.OUT/(a.view+'.csv'))]
    where = dict(sample=a.sample,method=a.method,panel=a.chip,target=a.target_rmse,stop=a.stop)
    if 'sample' in rows[0]:
        where['sample'] = a.sample or 'pooled'
    return [({k:r[k] for k in SHORT if k in r} if a.format=='table' else r)
            for r in rows if all(str(r.get(k))==str(x) for k,x in where.items() if x is not None)]


def prefix(method,total,t,stop,rows,seed,addresses):
    n = rule.prev.prefix(total,t)
    m,_,_ = rule.parameters(total,t,stop)
    if method=='nearby':
        m = alt.SHORT_BITS
    if rows is None:
        if seed is None or addresses is None or addresses<1:
            raise ValueError('Set --seed and --addresses before the audit.')
        if method=='shared':
            return list(rule.schedule(total,t,stop,seed,addresses))
        rng = Random(seed)
        plan = []
        for i in range(1,n+1):
            for j in range(1,m+1):
                x,y = rng.choice(rule.prev.PAIRS)
                plan.append(dict(slot=i,request=j,position_a=x,position_b=y,bit_index=rng.randrange(addresses)))
        return plan
    if method=='shared':
        out = rule.interval(rows,total,t,stop)
    else:
        if not isinstance(rows,list) or len(rows)!=n:
            raise ValueError(f'Expected {n} prefix slots.')
        y,counts = [],[]
        for row in rows:
            if not isinstance(row,dict) or set(row)!={'mean_pct','mismatches'}:
                raise ValueError('Use mean_pct and mismatches in each slot.')
            value,x = row['mean_pct'],row['mismatches']
            if (not rule.prev.rate(value) or value>100*20/36+1e-12 or type(x)!=int
                    or not 0<=x<=m or (value==0 and x)):
                raise ValueError('Check the full mean and count out of 160.')
            y.append(value)
            counts.append(x)
        noise = fmean(z*(100-z) for z in y)/(n*m)
        c,w = alt.nearby(total,t,stop,100*fmean(counts)/m,median(y),stdev(y),noise)
        out = rule.prev.base.summarize(c,c-w,c+w)
    return [dict(method=method,boards=n,bits=m,**out)]


def rates(row,n):
    if not isinstance(row,list) or len(row)!=n or not all(map(rule.prev.rate,row)):
        raise ValueError(f'Expected {n} percentages in plan order.')
    return row


def screen(data,seed):
    if not isinstance(data,dict) or set(data)-{'levels','ab','third','full','pairs'}:
        raise ValueError('Expected levels followed by ab, third, full and pairs.')
    levels = data.get('levels')
    if (not isinstance(levels,list) or len(levels)!=9 or
            not all(type(x) in (float,int) and isfinite(x) for x in levels) or len(set(levels))!=9):
        raise ValueError('Specify nine distinct temperatures in input position order.')
    order = sorted(range(1,10),key=lambda j:levels[j-1])
    seen = {}
    def request(stage,i,positions):
        return dict(stage=stage,slot=i+1,positions=[order[j-1] for j in positions])
    def record(i,positions,row):
        keys = list(combinations(positions,2))
        for pair,x in zip(keys,rates(row,len(keys))):
            if seen.setdefault((i,pair),x)!=x:
                raise ValueError('A previously read pair has a different value.')
    if 'ab' not in data:
        return [request('ab',i,(1,2)) for i in range(10)]
    ab = rates(data['ab'],10)
    for i,x in enumerate(ab):
        record(i,(1,2),[x])
    top = rule.shortlist(ab)
    if 'third' not in data:
        return [request('third',i,(1,2,3)) for i in top]
    third = data['third']
    if not isinstance(third,list) or len(third)!=3:
        raise ValueError('Provide three [AC,BC] rows.')
    for i,row in zip(top,third):
        record(i,(1,2,3),[ab[i],*rates(row,2)])
    chosen = rule.select(ab,third)
    plan = list(rule.requests(chosen,seed))
    if 'full' not in data and 'pairs' not in data:
        return [request('full',chosen,range(1,10))]+[request('pairs',i,p) for i,p in plan]
    full = data.get('full')
    record(chosen,range(1,10),full)
    pairs = data.get('pairs')
    if not isinstance(pairs,list) or len(pairs)!=10:
        raise ValueError('Supply ten rows of six pair percentages.')
    scores = {}
    for (i,p),row in zip(plan,pairs):
        record(i,p,row)
        scores.setdefault(i,[]).append(rule.prev.weighted(*row)-rule.control(*p[2:]))
    records = len({(i,j) for i,p in seen for j in p})
    return [dict(method='screen',boards=10,records=records,**rule.thermal(full,scores.values()))]

def live(a):
    if a.chip or a.sample:
        raise ValueError('Panel and sample filters are for reports.')
    data = None
    if a.input is not None:
        data = json.load(sys.stdin) if a.input=='-' else json.loads(Path(a.input).read_text())
        if data is None:
            raise ValueError('Empty observation payload.')
    if a.method in ('shared','nearby'):
        if a.stop not in ('24','36','48'):
            raise ValueError('Provide the actual --stop 24, 36 or 48.')
        return prefix(a.method,a.total,a.target_rmse,int(a.stop),data,a.seed,a.addresses)
    if a.method not in ('screen','blind') or a.seed is None:
        raise ValueError('Choose shared, nearby, screen or blind. UNO needs --seed.')
    if any(x is not None for x in (a.total,a.target_rmse,a.stop,a.addresses)):
        raise ValueError('Temperature schedules use ten boards and no early stop.')
    if a.method=='screen':
        if data is None:
            raise ValueError('Start with --input containing levels in record order.')
        return screen(data,a.seed)
    if data is None:
        return [dict(slot=i,positions=p) for i,p in alt.blocks(a.seed)]
    return [dict(method='blind',boards=10,records=47,**alt.blind_interval(data,a.seed))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--view',choices=VIEWS)
    group.add_argument('--schedule',action='store_true')
    group.add_argument('--input','--scores',help='JSON observations or - for stdin')
    parser.add_argument('--method',help='Live methods include shared, nearby, screen and blind')
    parser.add_argument('--chip')
    parser.add_argument('--sample',choices=('pooled','fresh','confirm'))
    parser.add_argument('--target-rmse',type=float,choices=tuple(rule.prev.PREFIX))
    parser.add_argument('--stop',choices=('all','early','24','36','48'))
    parser.add_argument('--total',type=int)
    parser.add_argument('--addresses',type=int)
    parser.add_argument('--seed',type=int)
    parser.add_argument('--format',choices=('table','json','csv'),default='table')
    a = parser.parse_args()
    try:
        if a.schedule or a.input is not None:
            rows = live(a)
        else:
            if any(x is not None for x in (a.seed,a.addresses,a.total)):
                raise ValueError('Use --schedule or --input for a live calculation.')
            if not a.view:
                a.view = 'xmc'
                a.method = a.method or 'shared'
                a.stop = a.stop or 'all'
            rows = report(a)
        if not rows:
            raise ValueError('No rows match these filters.')
        display.show(rows,a.format,None)
    except (OSError,ValueError,OverflowError) as exc:
        parser.error(str(exc))


if __name__=='__main__':
    main()
