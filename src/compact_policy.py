"""Frozen family split, reference estimator and training-only pruning rule."""
from itertools import combinations
import math
from statistics import fmean
from typing import NamedTuple

import correction

GROUPS = ('XMC','STM32','TalTech')
PANELS = dict(XMC2016='XMC', STM32='STM32', SRAM_1024x32_m16='TalTech',
              RF_128x64_m2_a='TalTech', RF_128x64_m2_b='TalTech',
              RF_128x64_m4_a='TalTech', RF_128x64_m4_b='TalTech')
RULES = ('rounds','trim','spread','tail','weak','dense')
MASKS = tuple(mask for n in range(7) for mask in combinations(RULES,n))
TOL = 1e-12
SEEDS = dict(main=20270128,stress=20270129,peaks=20270130)
TRIALS = 20000
BLOCKS = 20


class Source(NamedTuple):
    width: float
    lower: float
    upper: float
    excess: float


def fit_panel(panel):
    v = sorted(value for row in panel for value in row)
    lo,q1,mid,q3,hi = (correction.percentile(v,q) for q in (.125,.25,.5,.75,.875))
    k = len(v)//6
    return Source(q3-q1,math.sqrt(fmean((x-mid)**2 for x in v if x<lo)),
                  math.sqrt(fmean((x-mid)**2 for x in v if x>hi)),
                  math.fsum(x-v[-k-1] for x in v[-k:])/len(v))


def average(sources):
    return Source(*map(fmean,zip(*sources)))


def fit(originals,train):
    """Only open panels within the named training groups."""
    return average(average(fit_panel(originals[p]) for p,g in PANELS.items() if g==group)
                   for group in train)


def label(removed):
    return '+'.join(removed) or 'none'


def choose(train,by_group):
    """by_group[g] contains only training rows. Each score returns RMSE, rate (%)."""
    if set(train)!=set(by_group) or not all(by_group.values()):
        raise ValueError('훈련 집단을 확인해 주세요.')
    active = {r for rows in by_group.values() for row in rows for r in RULES if row.hits(r)}
    scores = []
    for mask in MASKS:
        differences = []
        for g in train:
            rows = by_group[g]
            differences.append(tuple(fmean(x) for x in zip(*(row.delta(mask) for row in rows))))
        worst,rate = map(max,zip(*differences))
        scores.append(dict(removed=label(mask),kept=len(RULES)-len(mask),
                           worst_rmse_pp=worst,worst_exceed_pp=rate,
                           avg_rmse_pp=fmean(d[0] for d in differences),
                           avg_exceed_pp=fmean(d[1] for d in differences),
                           observed=int(active.issuperset(mask)),passes=int(max(worst,rate)<=TOL)))

    def best(protect):
        return min((m for m,s in zip(MASKS,scores) if s['passes'] and (s['observed'] or not protect)),
                   key=lambda m:(-len(m),scores[MASKS.index(m)]['worst_rmse_pp'],
                                 scores[MASKS.index(m)]['worst_exceed_pp'],MASKS.index(m)))
    return best(True),best(False),scores
