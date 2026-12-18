"""Shared or single-year XMC verification with unchanged measurement support."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean, quantiles

import center48
import fold48_method as old
from fold48_method import PANELS, PREFIX, guard, prior

OUT = old.OUT.parent/'paired48'
MODEL = Path(__file__).with_name('paired48.json')


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def allowance(x):
    """Use residual mass between two thresholds, damped by the third moment."""
    return prior.clip(x[77]-x[78]-.21*x[61]-.10,0.,.05)


def multiplier(x,iqr,shift,b):
    factor = 1+prior.clip(sum(v*w for v,w in zip(x,b,strict=True)),-.20,.25)
    return guard.multiplier('guard_year',x,iqr,shift)*factor


def calculate(data,total,target,stop,source=None):
    if source is not None and source not in PANELS:
        raise ValueError('Unknown training year.')
    result = center48.calculate(data,total,target,stop)
    med,x = guard.features(data['prefix'],stop,target)
    params = models()
    key = str(target)
    b = params[source] if source else params['shared'][key]
    shift = fsum(v*w for v,w in zip(x,b,strict=True))
    center = med+shift
    if source:
        half = params['radius'][source][key]+allowance(x)
    else:
        means = [fmean(row['pairs_pct']) for row in data['prefix']]
        n = len(means)
        lo,_,hi = quantiles(means,n=4,method='inclusive')
        noise = fmean(y*(100-y) for y in means)/(n*prior.BITS)
        _,variance = prior.old.old.anchor(n,target,stop,med)
        scale = multiplier(x,hi-lo,shift,params['width'])
        half = prior.old.old.base.base.Z*sqrt(variance+noise)*.90*.55*scale
        half *= params['factors'][key][(24,36,48).index(stop)]
    result.update(prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='paired_transfer' if source else 'paired_year',training=source or 'both')
    return result
