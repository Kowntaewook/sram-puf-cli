"""Low-charge candidates selected on the follow-up. No data-dependent switching."""
from itertools import combinations
import math
import random
from statistics import fmean, variance

import portable48_method as base
import portable48_rules as rules


def choose(total,target,calendar=False):
    if target not in (.2,.3,.4,.5):
        raise ValueError('Choose a target of 0.2, 0.3, 0.4 or 0.5 pp.')
    primary = rules.route(total,calendar)
    if primary=='prefix36':
        return 'economy' if target>=.4 else 'prefix30'
    if primary=='six':
        return 'five'
    if primary=='sample4':
        base.check_panel(total,3)
        return 'sample3'
    return primary


def by_pair_plan(total,r,seed):
    if not 4<=total<=48 or r not in (2,3,4) or r>=total:
        raise ValueError('Choose 2, 3 or 4 distinct boards per pair below the frame size.')
    rng = random.Random(seed)
    for i,(a,b) in enumerate(combinations(range(1,10),2),1):
        yield dict(pair=i,position_a=a,position_b=b,boards=rng.sample(range(1,total+1),r))


def by_pair_interval(rows,total,r):
    """Independent SRS without replacement inside each of the 36 position pairs."""
    if (not 4<=total<=48 or r not in (2,3,4) or r>=total or not isinstance(rows,list)
            or len(rows)!=36 or any(not isinstance(row,list) or len(row)!=r or
                any(type(x) not in (float,int) or not 0<=x<=100 for x in row) for row in rows)):
        raise ValueError('Expected 36 rows of full pair scores, one per sampled board.')
    center = fmean(map(fmean,rows))
    v = fmean(map(variance,rows))*(1-r/total)/(36*r)
    if v<=0:
        raise ValueError('No residual variance.')
    half = base.critical(36*(r-1))*math.sqrt(v)
    return base.summarize(center,center-half,center+half)
