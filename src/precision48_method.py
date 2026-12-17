"""Experimental audit rules. All input rates and interval endpoints are percentages."""
from itertools import combinations
from math import sqrt
from random import Random
from statistics import fmean, median, stdev

import portable48_method as base

OUT = base.taltech.OUT/'precision48'
PREFIX = {.5:24, .4:24, .3:30, .2:36}
BITS = 512
REPEATED = 5
T5 = 2.570581835636314
PAIRS = tuple(combinations(range(1,10),2))
WARM = tuple(combinations(range(3,10),2))


def prefix(total,target):
    if type(total)!=int or total<=96 or target not in PREFIX:
        raise ValueError('Use a frame larger than 96 and a target of 0.2, 0.3, 0.4 or 0.5 pp.')
    return PREFIX[target]


def schedule(total,target,seed,addresses):
    n = prefix(total,target)
    if type(addresses)!=int or addresses<1:
        raise ValueError('Specify the number of usable bit addresses.')
    rng = Random(seed)
    for i in range(1,n+1):
        # Reserve positions 1 through 9 for each slot, even if a draw omits a position.
        for j in range(1,BITS+1):
            a,b = rng.choice(PAIRS)
            yield dict(slot=i,request=j,position_a=a,position_b=b,bit_index=rng.randrange(addresses))


def stabilized(n,total,bit_mean,full_median,full_sd,noise):
    """Shared scalar and vector algebra. The scale and shift are empirical heuristics."""
    h = sqrt(1/n-1/total)
    anchor = full_median/3
    scale = (n*anchor+(36-n)*full_sd)/48
    center = bit_mean - h*(n/24)*(full_sd-anchor)
    half = base.Z*((h*scale)**2+noise)**.5
    return center,half


def rate(x):
    return type(x) in (int,float) and 0<=x<=100


def interval(rows,total,target):
    n = prefix(total,target)
    if not isinstance(rows,list) or len(rows)!=n:
        raise ValueError(f'Expected {n} prefix slots.')
    full,counts = [],[]
    for row in rows:
        if not isinstance(row,dict) or set(row)!={'mean_pct','mismatches'}:
            raise ValueError('Each slot needs mean_pct and mismatches.')
        y,x = row['mean_pct'],row['mismatches']
        if (not rate(y) or type(x)!=int or not 0<=x<=BITS
                or (y==0 and x!=0) or (y==100 and x!=BITS)):
            raise ValueError('Check the full 36-pair mean (%) and the count out of 512.')
        full.append(y)
        counts.append(x)
    noise = fmean(y*(100-y) for y in full)/(n*BITS)
    center,half = stabilized(n,total,100*fmean(counts)/BITS,median(full),stdev(full),noise)
    if half<=0:
        raise ValueError('Zero estimated uncertainty.')
    return base.summarize(center,center-half,center+half)


def thermal_schedule(seed):
    rng = Random(seed)
    repeat = set(rng.sample(range(1,11),REPEATED))
    for i in range(1,11):
        for r in range(1,2+int(i in repeat)):
            a,b = rng.choice(WARM)
            yield dict(slot=i,replicate=r,cold_a=1,cold_b=2,position_a=a,position_b=b)


def weighted(ab,ai,aj,bi,bj,ij):
    """Unbiased estimate of the 36-pair mean from four records in rank order."""
    return (ab+3.5*(ai+aj+bi+bj)+21*ij)/36


def thermal_half(sum_squared_diffs):
    return T5*(sum_squared_diffs/(2*REPEATED)*(10-REPEATED/2)/100)**.5


def thermal_interval(rows,seed):
    plan = list(thermal_schedule(seed))
    if not isinstance(rows,list) or len(rows)!=len(plan):
        raise ValueError('Supply 15 rows in the order of the seeded temperature plan.')
    seen = {}
    scores = [[] for _ in range(10)]
    for item,row in zip(plan,rows):
        if not isinstance(row,list) or len(row)!=6 or not all(map(rate,row)):
            raise ValueError('Each request needs six pair percentages in lexicographic order.')
        i = item['slot']
        positions = (1,2,item['position_a'],item['position_b'])
        for pair,x in zip(combinations(positions,2),row):
            if seen.setdefault((i,pair),x)!=x:
                raise ValueError('The same stored pair has inconsistent scores.')
        scores[i-1].append(weighted(*row))
    center = fmean(map(fmean,scores))
    half = thermal_half(sum((r[0]-r[1])**2 for r in scores if len(r)==2))
    if half<=0:
        raise ValueError('Zero replicate variance. No interval.')
    return base.summarize(center,center-half,center+half)
