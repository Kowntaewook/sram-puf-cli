"""An XMC center and condition-dependent width for a fixed reservation."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean, quantiles

import scale48_method as old

OUT = old.OUT.parent/'local48'
MODEL = Path(__file__).with_name('local48.json')
PREFIX, prior, SCOPES, SIZE = old.PREFIX, old.prior, old.SCOPES, old.SIZE
PAIRS = (('scale','local'), ('scale_year','local_year'), ('scale_window','local_window'))
BY_SCOPE = dict(zip(('known','new-year','new-window'), (m for _,m in PAIRS), strict=True))


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def fallback():
    """One constant vector across both years, using the observed stop and triple skew."""
    b = old.fallback()
    b[0], b[1], b[2], b[16], b[63] = .231, .003, -.004, .20, -.12
    return b


def mix(raw):
    if len(raw) != old.old.SIZE:
        raise ValueError('Expected a raw 77-term fit.')
    padded = [*raw, *([0.]*len(old.LEVELS))]
    return [(a+b+c)/3 for a,b,c in zip(padded,old.fallback(),fallback(),strict=True)]


def coefficients(scope):
    if scope == 'known':
        return models()['joint']
    if scope == 'new-year':
        return fallback()
    if scope == 'new-window':
        return mix(models()['raw'])
    raise ValueError('Unknown training scope.')


def shape(method, spread, iqr, signal, shift):
    """Dimensionless local multiplier, clipped identically in the CLI and replay."""
    if method == 'local':
        d = .045*(spread-1.3) + .25*(shift-.1) + .2*(abs(signal)-.2)
    elif method == 'local_year':
        d = .3*(iqr-.4) - .15*signal + .75*(shift-.1) + .25*(abs(signal)-.2)
    elif method == 'local_window':
        d = .25*(iqr-.4) - .4*signal + 1.5*(shift-.1)
    else:
        raise ValueError('Unknown local method.')
    return prior.clip(1+d, .65, 1.4)


# Each value multiplies the original bridge half width.
UNIFORM = {'local':.76, 'local_year':.72, 'local_window':.71}
ADAPTIVE = {'local':{24:.72, 30:.71, 36:.69},
            'local_year':{24:.68, 30:.69, 36:.70},
            'local_window':{24:.66, 30:.67, 36:.68}}


def calculate(data, total, target, stop, scope='known'):
    result = old.old.old.old.old.center48.calculate(data,total,target,stop)
    med, x = old.features(data['prefix'],stop,target)
    b = coefficients(scope)
    center = med+fsum(v*w for v,w in zip(x,b,strict=True))
    means = [fmean(row['pairs_pct']) for row in data['prefix']]
    n = len(means)
    lo,_,hi = quantiles(means,n=4,method='inclusive')
    noise = fmean(y*(100-y) for y in means)/(n*prior.BITS)
    _, variance = prior.old.old.anchor(n,target,stop,med)
    method = BY_SCOPE[scope]
    multiplier = shape(method,x[5],hi-lo,x[16],center-med)
    factor = ADAPTIVE[method][n]*multiplier
    half = prior.old.old.base.base.Z*sqrt(variance+noise)*old.old.old.old.WIDTH*old.old.old.FACTOR*factor
    result.update(prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='local',scope=scope,factor=factor,multiplier=multiplier)
    return result
