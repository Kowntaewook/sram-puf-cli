"""Support-aware XMC audit center on the original reservation."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean, median, pvariance, quantiles

import moment48_method as old

OUT = old.OUT.parent/'stable48'
MODEL = Path(__file__).with_name('stable48.json')
PREFIX, WIDTH, prior = old.PREFIX, old.WIDTH, old.prior
PAIRS = (('joint','stable'), ('omit_year','stable_year'), ('omit_window','stable_window'))
KNOTS = (.03, .1, .5, 1., 2., 3.)
SIZE = 61  # 42 previous positions (one constrained to zero), six hinges, 13 interactions.


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def fallback():
    """A single training year cannot identify between-year slopes."""
    b = [0.]*SIZE
    b[0], b[16] = .09, .25
    return b


def profile(pairs, triples):
    mean = fmean(pairs)
    x = [p-mean for p in pairs]
    sd = sqrt(pvariance(triples))

    def knots(values):
        q = quantiles(values, n=20, method='inclusive')
        return (q[1], q[4], q[14], q[17])

    return (*(max(0., sd-k) for k in KNOTS),
            median(x), max(x), min(x), fmean(map(abs,x)), sqrt(pvariance(x)),
            *knots(x), *knots([t-mean for t in triples]))


def features(rows, stop, target):
    med, x = old.features(rows, stop, target)
    profiles = []
    for row in rows:
        pairs = row['pairs_pct']
        scores = [(pairs[a]+pairs[b]+pairs[c])/3 for a,b,c in prior.old.boot.TRIPLE_PAIRS]
        d = fmean(pairs)-med
        q = profile(pairs, scores)
        profiles.append((*q[:6], *(d*u for u in q[6:])))
    return med, [*x, *map(fmean,zip(*profiles))]


def calculate(data, total, target, stop):
    result = old.center48.calculate(data, total, target, stop)
    med, x = features(data['prefix'], stop, target)
    center = med+fsum(v*b for v,b in zip(x, models()['joint'], strict=True))
    # Match the batch width directly. Subtracting the previous, randomized
    # endpoints can carry a rounding bit from the discarded bit-sample center.
    means = [fmean(row['pairs_pct']) for row in data['prefix']]
    n = len(means)
    noise = fmean(y*(100-y) for y in means)/(n*prior.BITS)
    _, variance = prior.old.old.anchor(n, target, stop, med)
    half = prior.old.old.base.base.Z*sqrt(variance+noise)*WIDTH
    result.update(prior.old.old.base.base.summarize(center, center-half, center+half),
                  method='stable')
    return result
