"""Follow-up candidates for consecutive starts and unreliable temperature metadata."""
from itertools import combinations
from math import sqrt
from random import Random
from statistics import fmean

import transfer48_method as main

SHORT_BITS = 160
PAIR_BITS = 256
# 47 observations. Each level occurs on five or six boards, each pair on two or three.
BLOCKS = ((0,5,6,7),(1,6,7,8),(3,4,6,8),(0,1,2,3,6),(0,1,2,4,7),
          (0,1,4,5,8),(0,2,3,7,8),(1,3,5,6,7),(2,3,4,5,7),(2,4,5,6,8))
THRESHOLD = 30.
ALLOWANCE = .42


def nearby(total,t,stop,bit_mean,med,s,noise):
    """Scalar and NumPy version for nine consecutive starts only."""
    n = main.prev.prefix(total,t)
    h = sqrt(1/n-1/total)
    anchor = 1.2+(n-24)/120
    center = bit_mean-1.25*h*(s-anchor)-(stop>24)*max(0,t-.3)/2
    scale = .943+(n-24)/275+.17*(s-1.2)+.12*(med/3-1.2)
    scale = scale-.025*(stop==36)+(.04 if t>=.3 else .02)*(stop==48)
    return center,main.prev.base.Z*((h*scale)**2+noise)**.5


def blocks(seed):
    rng = Random(seed)
    slots = rng.sample(range(1,11),10)
    positions = rng.sample(range(1,10),9)
    for i,group in zip(slots,BLOCKS):
        yield i,[positions[j] for j in group]


def blind_bounds(sample,noise,spread,hit,excess):
    # At most one exceptional record, affecting 8 out of 360 board pairs.
    center = sample + hit*excess/45 + (1-hit)*ALLOWANCE
    factor = .156+hit*.016
    se = (noise+(spread*factor)**2)**.5
    half = (1.644854+hit*(1.959964-1.644854))*se + (1-hit)*ALLOWANCE
    return center,half


def blind_interval(rows,seed):
    """Rows follow block order. Each column of the analysis is one latent rank pair."""
    groups = {k:[] for k in combinations(range(9),2)}
    if not isinstance(rows,list) or len(rows)!=10:
        raise ValueError('Provide ten lists of full pair percentages in block order.')
    for block,row in zip(BLOCKS,rows):
        keys = list(combinations(block,2))
        if not isinstance(row,list) or len(row)!=len(keys) or not all(map(main.prev.rate,row)):
            raise ValueError('Check the number and range of full scores in each block.')
        for k,x in zip(keys,row):
            groups[k].append(x)
    rng = Random(f'bits-{seed}')
    mu,ss,high = [],[],[]
    num = 0
    for values in groups.values():
        low = [v for v in values if v<=THRESHOLD]
        if not low:
            raise ValueError('No usable observation for a pair.')
        mean = fmean(low)
        mu.append(mean)
        ss.extend((v-mean)**2 for v in low)
        high.extend(v-mean for v in values if v>THRESHOLD)
        num += len(low)
    # Exact conditional Bernoulli sampling from the clean group means.
    hits = sum(rng.random()<v/100 for v in mu for _ in range(PAIR_BITS))
    obs = 100*hits/(36*PAIR_BITS)
    noise = fmean(v*(100-v) for v in mu)/(36*PAIR_BITS)
    center,half = blind_bounds(obs,noise,sqrt(sum(ss)/num),int(bool(high)),fmean(high or [0]))
    if half<=0:
        raise ValueError('Zero estimated uncertainty.')
    return main.prev.base.summarize(center,center-half,center+half)
