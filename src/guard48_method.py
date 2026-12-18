"""Bias-weighted XMC estimation with fixed pre-measurement support."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean, quantiles

import center48
import trim48_method as old
from trim48_method import features, width_features, PREFIX, prior, SCOPES, SIZE

OUT = old.OUT.parent/'guard48'
MODEL = Path(__file__).with_name('guard48.json')
PAIRS = (('trim','guard'), ('trim_year','guard_year'), ('trim_window','guard_window'))
BY_SCOPE = {'known':'guard','new-year':'guard_year','new-window':'guard_window'}


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def fallback():
    """One development vector shared by both years, without a panel identifier."""
    return models()['shared']


def mix(local,shared):
    if len(local)!=old.old.SIZE or len(shared)!=SIZE:
        raise ValueError('Unexpected number of predictors.')
    return [.6*a+.4*b for a,b in zip([*local,*([0.]*(SIZE-len(local)))],shared,strict=True)]


def coefficients(scope,target):
    if scope=='known':
        return models()['target'][str(target)]
    if scope=='new-year':
        return fallback()
    if scope=='new-window':
        return mix(old.old.coefficients(scope),fallback())
    raise ValueError('Unknown training scope.')


def multiplier(method,x,iqr,shift):
    a = width_features(x,iqr,shift)
    b = models()['width'][method]
    estimate = sum(v*w for v,w in zip(a,b,strict=True))
    return prior.clip(estimate,.15,1.0)

# Historical maxima of per-cell 95th percentiles with an extra calibration step.
BASELINE = {
    'guard': {0.2: (0.98, 0.98, 0.98), 0.3: (0.9, 0.9, 0.9), 0.4: (0.89, 0.89, 0.89), 0.5: (0.91, 0.91, 0.91)},
    'guard_year': {0.2: (0.76, 0.8, 0.76), 0.3: (0.79, 0.77, 0.77), 0.4: (0.84, 0.82, 0.82), 0.5: (0.84, 0.83, 0.86)},
    'guard_window': {0.2: (0.84, 0.87, 0.84), 0.3: (0.85, 0.84, 0.84), 0.4: (0.86, 0.85, 0.85), 0.5: (0.86, 0.86, 0.86)},
}
FACTORS = {
    'guard': {0.2: (1.23, 1.23, 1.23), 0.3: (1.11, 1.11, 1.11), 0.4: (1.1, 1.1, 1.14), 0.5: (1.17, 1.17, 1.19)},
    'guard_year': {0.2: (1.17, 1.17, 1.17), 0.3: (1.15, 1.15, 1.15), 0.4: (1.14, 1.14, 1.28), 0.5: (1.12, 1.19, 1.46)},
    'guard_window': {0.2: (1.18, 1.18, 1.18), 0.3: (1.14, 1.14, 1.14), 0.4: (1.11, 1.11, 1.18), 0.5: (1.1, 1.14, 1.25)},
}


def calculate(data,total,target,stop,scope='known'):
    result = center48.calculate(data,total,target,stop)
    med,x = features(data['prefix'],stop,target)
    b = coefficients(scope,target)
    shift = fsum(v*w for v,w in zip(x,b,strict=True))
    center = med+shift
    means = [fmean(row['pairs_pct']) for row in data['prefix']]
    n = len(means)
    lo,_,hi = quantiles(means,n=4,method='inclusive')
    noise = fmean(y*(100-y) for y in means)/(n*prior.BITS)
    _,variance = prior.old.old.anchor(n,target,stop,med)
    method = BY_SCOPE[scope]
    factor = multiplier(method,x,hi-lo,shift)
    predicted = prior.old.old.base.base.Z*sqrt(variance+noise)*.90*.55*factor
    calibration = FACTORS[method][target][(24,36,48).index(stop)]
    half = predicted*calibration
    result.update(prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='guard',scope=scope,predicted_quantile_pp=predicted,
                  factor=calibration)
    return result
