"""XMC verification with a single available year or both complete panels."""
from functools import lru_cache
import json
from math import fsum
from pathlib import Path

import paired48_method as previous
from paired48_method import PANELS, PREFIX, guard, prior

OUT = previous.OUT.parent/'resilient48'
MODEL = Path(__file__).with_name('resilient48.json')
# Indices include the initial median error at zero.
FEATURES = (5,7,9,17,27,62,64,67,68,75,78,79,80,84,87,88,92)
PRODUCTS = tuple((i,j) for a,i in enumerate(FEATURES) for j in FEATURES[a:])



@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def radius(x,n):
    """One pre-specified profile rule for every source and omission, in pp."""
    score = x[77]-x[78]-.23*x[61]-.09
    offset = 1.3*score-.012+.35*(x[64]-.32)+.26*x[63]
    return .148*(24/n)**.5+prior.clip(abs(offset),0.,.085)


def calculate(data,total,target,stop,source=None,omit='none'):
    params = models()
    if source is None:
        if omit!='none':
            raise ValueError('The shared fit needs both complete panels.')
        result = previous.calculate(data,total,target,stop)
        half = result['width_pp']/2
        b = params['shared'][str(target)]
        method = 'joint_shared'
    else:
        if source not in PANELS or omit not in params[source]:
            raise ValueError('Choose a training year and at most one known missing window.')
        result = previous.center48.calculate(data,total,target,stop)
        b = params[source][omit]['regularized']
        method = 'regularized'
    med,x = guard.features(data['prefix'],stop,target)
    if source:
        half = radius(x,PREFIX[target])
    else:
        x.extend([x[i-1]*x[j-1] for i,j in PRODUCTS])
    center = med+fsum(v*w for v,w in zip(x,b,strict=True))
    result.update(prior.old.old.base.base.summarize(center,center-half,center+half),
                  method=method,training=source or 'both',omitted=omit)
    return result
