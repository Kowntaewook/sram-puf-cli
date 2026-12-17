"""Follow-up designs after inspecting the first two seeds. Standard library only."""
from itertools import combinations
from random import Random
from statistics import fmean, median, stdev

import precision48_method as rule

BITS = 40
METHODS = ('stable512','stable40','staged')
THERMAL = ('cold2','distinct')


def draws(method,stop):
    if method not in METHODS or stop not in (24,36,48):
        raise ValueError('Choose a prefix method and the observed stopping count (24, 36 or 48).')
    return rule.BITS if method=='stable512' or (method=='staged' and stop==24) else BITS


def schedule(total,target,seed,addresses,m):
    for item in rule.schedule(total,target,seed,addresses):
        if item['request']<=m:
            yield item


def interval(rows,total,target,m):
    n = rule.prefix(total,target)
    if not isinstance(rows,list) or len(rows)!=n:
        raise ValueError(f'Expected {n} prefix slots.')
    full,counts = [],[]
    for row in rows:
        if not isinstance(row,dict) or set(row)!={'mean_pct','mismatches'}:
            raise ValueError('Each slot needs mean_pct and mismatches.')
        y,x = row['mean_pct'],row['mismatches']
        # With b ones at a bit, at most max b*(9-b) = 20 of the 36 pairs disagree.
        if (not rule.rate(y) or y>100*20/36+1e-12 or type(x)!=int or
                not 0<=x<=m or (y==0 and x)):
            raise ValueError(f'Check the 36-pair binary mean (%) and count out of {m}.')
        full.append(y)
        counts.append(x)
    if m==rule.BITS:
        return rule.interval(rows,total,target)
    noise = fmean(y*(100-y) for y in full)/(n*m)
    center,half = rule.stabilized(n,total,100*fmean(counts)/m,median(full),stdev(full),noise)
    if half<=0:
        raise ValueError('Zero estimated uncertainty.')
    return rule.base.summarize(center,center-half,center+half)


def distinct_schedule(seed):
    rng = Random(f'distinct-{seed}')
    for item in rule.thermal_schedule(seed):
        pair = (item['position_a'],item['position_b'])
        if item['replicate']==1:
            first = pair
        elif pair==first:
            item['position_a'],item['position_b'] = rng.choice([p for p in rule.WARM if p!=first])
        yield item


def distinct_half(sum_squared_diffs):
    k = rule.REPEATED
    return rule.T5*(sum_squared_diffs/(2*k)*(10*20/21-k/2)/100)**.5


def distinct_interval(rows,seed):
    plan = list(distinct_schedule(seed))
    if not isinstance(rows,list) or len(rows)!=len(plan):
        raise ValueError('Supply 15 rows in the order of the distinct-pair plan.')
    seen = {}
    scores = [[] for _ in range(10)]
    for item,row in zip(plan,rows):
        if not isinstance(row,list) or len(row)!=6 or not all(map(rule.rate,row)):
            raise ValueError('Each request needs six pair percentages in lexicographic order.')
        i = item['slot']
        positions = (1,2,item['position_a'],item['position_b'])
        for pair,x in zip(combinations(positions,2),row):
            if seen.setdefault((i,pair),x)!=x:
                raise ValueError('The same stored pair has inconsistent scores.')
        scores[i-1].append(rule.weighted(*row))
    center = fmean(map(fmean,scores))
    half = distinct_half(sum((r[0]-r[1])**2 for r in scores if len(r)==2))
    if half<=0:
        raise ValueError('Zero replicate variance. No interval.')
    return rule.base.summarize(center,center-half,center+half)
