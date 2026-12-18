"""Robust location terms and calibrated intervals from the original XMC reservation."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean, quantiles

import center48
import local48_method as old

OUT = old.OUT.parent/'trim48'
MODEL = Path(__file__).with_name('trim48.json')
PREFIX, prior, SCOPES = old.PREFIX, old.prior, old.SCOPES
PAIRS = (('local','trim'), ('local_year','trim_year'), ('local_window','trim_window'))
BY_SCOPE = {'known':'trim','new-year':'trim_year','new-window':'trim_window'}
LIMITS = (.1,.2,.4,.8,1.6,3.2)
SIZE = old.SIZE+2*len(LIMITS)


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def features(rows, stop, target):
    med, x = old.old.features(rows,stop,target)
    deviations = [fmean(r['pairs_pct'])-med for r in rows]
    for limit in LIMITS:
        clipped = [prior.clip(d,-limit,limit) for d in deviations]
        x.extend((fmean(clipped),fmean(map(abs,clipped))))
    return med,x


def fallback():
    """One common vector for either panel, frozen after historical development."""
    b = [0.]*SIZE
    b[0:4] = .2405,.016,.003,-.04
    b[6],b[16] = -.013,.10
    b[61],b[63] = -.07,-.41
    b[65],b[66],b[79] = -.46,.85,-1.03
    b[88],b[89] = 1.1,.23
    return b


def mix(previous):
    """Blend the already window-excluded local vector with the shared correction."""
    if len(previous)!=old.SIZE:
        raise ValueError('Expected an 84-term local predictor.')
    padded = [*previous,*([0.]*(SIZE-old.SIZE))]
    return [.6*a+.4*b for a,b in zip(padded,fallback(),strict=True)]


def coefficients(scope):
    if scope == 'known':
        return models()['joint']
    if scope == 'new-year':
        return fallback()
    if scope == 'new-window':
        return mix(old.coefficients('new-window'))
    raise ValueError('Unknown training scope.')


def width_features(x,iqr,shift):
    return [*x,iqr,abs(x[16]),shift,abs(shift-.1),abs(x[4]),abs(x[8])]


def multiplier(method,x,iqr,shift):
    a = width_features(x,iqr,shift)
    b = models()['width'][method]
    estimate = sum(v*w for v,w in zip(a,b,strict=True))
    return prior.clip(estimate,.10,.42)

# Historical maxima of per-cell 95th percentiles with an extra calibration step.
BASELINE = {'trim':{24:.98,30:.97,36:.97},'trim_year':{24:.96,30:.96,36:.96},
            'trim_window':{24:.97,30:.97,36:.97}}
FACTORS = {'trim':{24:2.84,30:2.92,36:2.96},'trim_year':{24:2.84,30:2.96,36:3.04},
           'trim_window':{24:2.92,30:2.96,36:3.00}}


def calculate(data,total,target,stop,scope='known'):
    result = center48.calculate(data,total,target,stop)
    med,x = features(data['prefix'],stop,target)
    b = coefficients(scope)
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
    half = predicted*FACTORS[method][n]
    result.update(prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='trim',scope=scope,predicted_abs_error_pp=predicted,
                  factor=FACTORS[method][n])
    return result
