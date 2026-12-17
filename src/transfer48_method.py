"""Shared XMC interval and adaptive temperature schedule. No archive access."""
from itertools import combinations
from math import ceil, sqrt
from random import Random
from statistics import fmean, median, stdev, variance

import precision48_method as prev

OUT = prev.base.taltech.OUT/'transfer48'
T = {4:2.7764451051977987,5:2.570581835636314,6:2.4469118511449692,
     7:2.3646242515927844,8:2.306004135204166,9:2.262157162854099}
BETA = .8


def parameters(total,target,stop):
    """Exploratory shared coefficients, with t in percentage points."""
    n = prev.prefix(total,target)
    r = 10*(target-.35)
    if stop==24:
        h = sqrt(1/n-1/total)
        return 640,h*(.35-target/2),.967-(n-24)/300
    if stop==36:
        return 256,-.05-.03*r-(.02 if r>0 else -.02),.960+.005*r+.006*r*r
    if stop==48:
        return 640,-.1-.06*r,.98+.012*r+.007*r*r
    raise ValueError('Specify the actual stopping count (24, 36 or 48).')


def schedule(total,target,stop,seed,addresses):
    m,_,_ = parameters(total,target,stop)
    if type(addresses)!=int or addresses<1:
        raise ValueError('Provide the number of usable bit addresses.')
    rng = Random(seed)
    for i in range(1,prev.prefix(total,target)+1):
        for j in range(1,m+1):
            a,b = rng.choice(prev.PAIRS)
            yield dict(slot=i,request=j,position_a=a,position_b=b,bit_index=rng.randrange(addresses))


def interval(rows,total,target,stop):
    m,shift,factor = parameters(total,target,stop)
    n = prev.prefix(total,target)
    if not isinstance(rows,list) or len(rows)!=n:
        raise ValueError(f'Expected {n} prefix slots.')
    means,counts = [],[]
    for row in rows:
        if not isinstance(row,dict) or set(row)!={'mean_pct','mismatches'}:
            raise ValueError('Each slot needs mean_pct and mismatches.')
        y,x = row['mean_pct'],row['mismatches']
        if (not prev.rate(y) or y>100*20/36+1e-12 or type(x)!=int or
                not 0<=x<=m or (y==0 and x)):
            raise ValueError(f'Check the 36-pair mean and the count out of {m}.')
        means.append(y)
        counts.append(x)
    noise = fmean(y*(100-y) for y in means)/(n*m)
    center,half = prev.stabilized(n,total,100*fmean(counts)/m,median(means),stdev(means),noise)
    if half<=0:
        raise ValueError('Zero estimated uncertainty.')
    center += shift
    return prev.base.summarize(center,center-factor*half,center+factor*half)


def shortlist(ab):
    return sorted(range(10),key=lambda i:(-ab[i],i))[:3]


def select(ab,third):
    """Ranks A,B,C are the three lowest temperatures. Compare per rank gap."""
    candidates = shortlist(ab)
    risk = {i:max(ab[i],ac/2,bc) for i,(ac,bc) in zip(candidates,third)}
    return min(candidates,key=lambda i:(-risk[i],i))


def requests(selected,seed):
    """Yield zero-based slots and one-based temperature ranks."""
    rng = Random(seed)
    for i in rng.sample([j for j in range(10) if j!=selected],5):
        for a,b in rng.sample(prev.WARM,2):
            yield i,(1,2,a,b)


def control(a,b):
    # Average gap over all 36 pairs is 10/3. This preserves the conditional target.
    return BETA*(prev.weighted(1,a-1,b-1,a-2,b-2,b-a)-10/3)


def thermal(full,paired):
    means = list(map(fmean,paired))
    center = (fmean(full)+9*fmean(means))/10
    first = (1-5/9)*variance(means)/5
    second = (1-2/21)*fmean(map(variance,paired))/18
    if first+second<=0:
        raise ValueError('Zero estimated uncertainty.')
    df = ceil((first+second)**2/(first**2/4+second**2/5))
    half = .9*sqrt(first+second)*T[min(9,max(4,df))]
    return prev.base.summarize(center,center-half,center+half)
