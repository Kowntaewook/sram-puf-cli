"""Choose a historical shared model or a source-only calibration before observing scores."""
from functools import lru_cache
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean, quantiles

import center48
import guard48_method as guard
from guard48_method import PREFIX, prior

OUT = guard.OUT.parent/'fold48'
MODEL = Path(__file__).with_name('fold48.json')
PANELS = ('XMC2015','XMC2016')


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


RADII = {'XMC2015': {'legacy': {0.2: 0.125, 0.3: 0.145, 0.4: 0.175, 0.5: 0.17},
             'small': {0.2: 0.185, 0.3: 0.195, 0.4: 0.21, 0.5: 0.21},
             'uniform': {0.2: 0.15, 0.3: 0.175, 0.4: 0.215, 0.5: 0.215}},
 'XMC2016': {'legacy': {0.2: 0.105, 0.3: 0.12, 0.4: 0.14, 0.5: 0.14},
             'small': {0.2: 0.165, 0.3: 0.175, 0.4: 0.2, 0.5: 0.2},
             'uniform': {0.2: 0.115, 0.3: 0.13, 0.4: 0.15, 0.5: 0.15}}}
FACTORS = {0.2: (1.14, 1.15, 1.14),
 0.3: (1.13, 1.13, 1.13),
 0.4: (1.1, 1.1, 1.24),
 0.5: (1.09, 1.15, 1.4)}


def calculate(data,total,target,stop,source=None):
    """Use a named training panel for transfer. Omit it for the historical shared fit."""
    if source is not None and source not in PANELS:
        raise ValueError('Unknown training year.')
    result = center48.calculate(data,total,target,stop)
    med,x = guard.features(data['prefix'],stop,target)
    b = models()[source]['small'] if source else models()['shared'][str(target)]
    shift = fsum(v*w for v,w in zip(x,b,strict=True))
    center = med+shift
    if source:
        half = RADII[source]['small'][target]
    else:
        means = [fmean(row['pairs_pct']) for row in data['prefix']]
        n = len(means)
        lo,_,hi = quantiles(means,n=4,method='inclusive')
        noise = fmean(y*(100-y) for y in means)/(n*prior.BITS)
        _,variance = prior.old.old.anchor(n,target,stop,med)
        scale = guard.multiplier('guard_year',x,hi-lo,shift)
        half = prior.old.old.base.base.Z*sqrt(variance+noise)*.90*.55*scale
        half *= FACTORS[target][(24,36,48).index(stop)]
    result.update(prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='fold_excluded' if source else 'fold_year',training=source or 'both')
    return result
