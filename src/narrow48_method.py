"""XMC audit center using the shape of already reserved pair and triple scores."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean, pvariance

import stable48_method as old

OUT = old.OUT.parent/'narrow48'
MODEL = Path(__file__).with_name('narrow48.json')
PREFIX, prior = old.PREFIX, old.prior
PAIRS = (('stable','narrow'), ('stable_year','narrow_year'), ('stable_window','narrow_window'))
LEVELS = (.05, .1, .25, .5, 1., 2., 4.)
SIZE = old.SIZE + 4 + len(LEVELS)
FACTOR = .55


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def fallback():
    b = old.fallback() + [0.]*(SIZE-old.SIZE)
    b[0], b[old.SIZE] = .11, -.05
    return b


def profile(pairs, triples):
    mean = fmean(pairs)
    scale = .03 + sqrt(pvariance(triples))
    x = [p-mean for p in pairs]
    z = [p-mean for p in triples]
    def moments(d):
        return tuple(fmean(v**k for v in d)/scale**k for k in (3,4))
    # Round only for comparisons at exact decimal thresholds.
    absolute = [round(abs(v),10) for v in x]
    return (*moments(x), *moments(z),
            *(fmean(v > k for v in absolute) for k in LEVELS))


def features(rows, stop, target):
    med, x = old.features(rows, stop, target)
    profiles = []
    for row in rows:
        pairs = row['pairs_pct']
        scores = [(pairs[a]+pairs[b]+pairs[c])/3 for a,b,c in prior.old.boot.TRIPLE_PAIRS]
        profiles.append(profile(pairs, scores))
    return med, [*x, *map(fmean,zip(*profiles))]


def calculate(data, total, target, stop):
    result = old.old.center48.calculate(data, total, target, stop)
    med, x = features(data['prefix'], stop, target)
    center = med+fsum(v*b for v,b in zip(x,models()['joint'],strict=True))
    means = [fmean(row['pairs_pct']) for row in data['prefix']]
    n = len(means)
    noise = fmean(y*(100-y) for y in means)/(n*prior.BITS)
    _, variance = prior.old.old.anchor(n, target, stop, med)
    half = prior.old.old.base.base.Z*sqrt(variance+noise)*old.WIDTH*FACTOR
    result.update(prior.old.old.base.base.summarize(center, center-half, center+half),
                  method='narrow')
    return result
