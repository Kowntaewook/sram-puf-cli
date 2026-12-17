"""Estimate an XMC verification center and its error scale from reserved records."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean

import bridge48_method as old

OUT = old.OUT.parent/'scale48'
MODEL = Path(__file__).with_name('scale48.json')
PREFIX, prior, SCOPES = old.PREFIX, old.prior, old.SCOPES
LEVELS = old.old.LEVELS
SIZE = old.SIZE + len(LEVELS)


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def profile(pairs):
    """Remove the shared start effects before counting tail events."""
    mean = fmean(pairs)
    effects = [fsum(pairs[j]-mean for j in edges)/7 for edges in old.PAIRED]
    absolute = [round(abs(x-mean-effects[i]-effects[j]),10)
                for x,(i,j) in zip(pairs,prior.old.boot.PAIRS,strict=True)]
    return tuple(fmean(x > cutoff for x in absolute) for cutoff in LEVELS)


def features(rows, stop, target):
    med, x = old.features(rows, stop, target)
    tails = [profile(r['pairs_pct']) for r in rows]
    return med, [*x, *map(fmean,zip(*tails))]

PAIRS = (('bridge','scale'), ('bridge_year','scale_year'), ('bridge_window','scale_window'))


def fallback():
    """One bounded shift for either year, without a panel identifier."""
    b = [0.]*SIZE
    b[0], b[16], b[61] = .23, .24, -.08
    b[65], b[66], b[old.SIZE+2] = -.35, .6, -.7
    return b


def mix(raw):
    """Use the 77-term refit for unseen windows, before adding the shared shift."""
    if len(raw) != old.SIZE:
        raise ValueError('Expected an unmixed bridge fit.')
    padded = [*raw, *([0.]*len(LEVELS))]
    return [.4*a+.6*b for a,b in zip(padded,fallback(),strict=True)]


def coefficients(scope):
    if scope == 'known':
        return models()['joint']
    if scope == 'new-year':
        return fallback()
    if scope == 'new-window':
        return mix(old.models()['joint'])
    raise ValueError('Unknown training scope.')


# One factor per scope. The bridge half width already includes 0.90 and 0.55.
FACTORS = {'scale':.80, 'scale_year':.75, 'scale_window':.73}
BY_SCOPE = {'known':'scale', 'new-year':'scale_year', 'new-window':'scale_window'}


def calculate(data, total, target, stop, scope='known'):
    result = old.old.old.old.center48.calculate(data,total,target,stop)
    med, x = features(data['prefix'],stop,target)
    b = coefficients(scope)
    center = med+fsum(v*w for v,w in zip(x,b,strict=True))
    means = [fmean(row['pairs_pct']) for row in data['prefix']]
    n = len(means)
    noise = fmean(y*(100-y) for y in means)/(n*prior.BITS)
    _, variance = prior.old.old.anchor(n,target,stop,med)
    factor = FACTORS[BY_SCOPE[scope]]
    half = prior.old.old.base.base.Z*sqrt(variance+noise)*old.old.old.WIDTH*old.old.FACTOR*factor
    result.update(prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='scale',scope=scope,factor=factor)
    return result
