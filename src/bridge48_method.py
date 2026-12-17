"""Control the shift in estimated XMC interval centers on unseen boot windows."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean, quantiles

import narrow48_method as old

OUT = old.OUT.parent/'bridge48'
MODEL = Path(__file__).with_name('bridge48.json')
PREFIX, prior = old.PREFIX, old.prior
PAIRS = (('narrow','bridge'), ('narrow_year','bridge_year'), ('narrow_window','bridge_window'))
SIZE = old.SIZE+5
SCOPES = ('known','new-window','new-year')
PAIRED = tuple(tuple(j for j,p in enumerate(prior.old.boot.PAIRS) if i in p)
               for i in range(9))


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def fallback():
    b = old.fallback()+[0.]*5
    b[0], b[16], b[old.old.SIZE] = .14, .22, -.10
    return b


def adapt(b, scope):
    """Choose training support before scoring, without the observed errors."""
    if scope not in SCOPES:
        raise ValueError('Unknown calibration scope.')
    if scope == 'known':
        return b
    if scope == 'new-year':
        return fallback()
    return [(x+y)/2 for x,y in zip(b,fallback(),strict=True)]


def profile(pairs):
    # Subtract both endpoint effects from each edge of the complete nine-start graph.
    mean = fmean(pairs)
    effects = [fsum(pairs[j]-mean for j in edges)/7 for edges in PAIRED]
    residuals = [x-mean-effects[i]-effects[j]
                 for x,(i,j) in zip(pairs,prior.old.boot.PAIRS,strict=True)]
    q = quantiles(residuals,n=20,method='inclusive')
    return q[1],q[4],q[9],q[14],q[17]


def features(rows, stop, target):
    med, x = old.features(rows, stop, target)
    residuals = [profile(r['pairs_pct']) for r in rows]
    return med, [*x, *map(fmean,zip(*residuals))]


def calculate(data, total, target, stop, scope='known'):
    result = old.old.old.center48.calculate(data,total,target,stop)
    med, x = features(data['prefix'],stop,target)
    b = adapt(models()['joint'],scope)
    center = med+fsum(v*w for v,w in zip(x,b,strict=True))
    means = [fmean(row['pairs_pct']) for row in data['prefix']]
    n = len(means)
    noise = fmean(y*(100-y) for y in means)/(n*prior.BITS)
    _, variance = prior.old.old.anchor(n,target,stop,med)
    half = prior.old.old.base.base.Z*sqrt(variance+noise)*old.old.WIDTH*old.FACTOR
    result.update(prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='bridge',scope=scope)
    return result
