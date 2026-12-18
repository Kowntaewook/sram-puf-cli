"""Rank two fixed XMC centers with bounded products of observed profile features."""
from math import fsum

import center48
import switch48_method as previous
from switch48_method import CONTROLS, PANELS, PREFIX, guard, models, radius
from tail48_method import clip

OUT = previous.OUT.parent/'rank48'
METHODS = ('switch','rank')
MARGIN = .15

# Zero-based guard.features positions, rounded locations and scales.
# All score constants were explored on historical assignments from both panels.
SCALE = {
    12:(.02365,.0018), 6:(.65,.53), 61:(.4,.27), 22:(.015,.11),
    74:(.04,.075), 63:(-.004,.045), 64:(.32,.10), 65:(.38,.055),
    77:(.30,.075), 78:(.115,.05), 83:(.014,.016), 26:(-2.64,.23),
}
LINEAR = {6:-1,61:4,22:-1,64:2,65:-7,83:-1}
# Each entry is (first position, second position, coefficient in tenths).
PRODUCTS = (
    (12,64,2),(12,78,1),(12,26,1),(6,6,1),(6,63,-1),(6,64,1),(6,26,1),
    (61,61,-3),(61,74,2),(61,64,4),(61,77,-3),(61,78,-1),(61,26,2),
    (22,22,-1),(22,63,-1),(22,65,2),(22,77,3),(22,26,-2),
    (74,74,-6),(74,63,1),(74,64,-2),(63,64,1),(63,83,-2),(64,64,-2),
    (77,77,-1),(77,83,-3),(77,26,2),(83,83,3),(26,26,-1),
)


def direction(x,interactions=True):
    """Same scalar and array rule. No labels, panel identifiers or frame mean."""
    z = {i:(x[i]-loc)/scale for i,(loc,scale) in SCALE.items()}
    score = 6+sum(w*z[i] for i,w in LINEAR.items())
    if interactions:
        score += sum(w*clip(z[i]*z[j],-4.,4.) for i,j,w in PRODUCTS)
    return previous.direction(x)+score/10


def choose(delta,score,half,skew):
    # The old gate compares the score to ±.30. Rescale only the directional margin.
    return previous.choose(delta,score*(.30/MARGIN),half,skew)


def calculate(data,total,target,stop,source,omit='none'):
    if source not in PANELS or omit not in models()[source]:
        raise ValueError('Specify a training year and at most one known missing training window.')
    result = center48.calculate(data,total,target,stop)
    med,x = guard.features(data['prefix'],stop,target)
    params = models()[source][omit]
    blend,reg = [fsum(v*w for v,w in zip(x,params[m],strict=True)) for m in CONTROLS]
    half = radius(x,PREFIX[target])
    delta = blend-reg
    skew = params['blend_transfer'][61]
    score = direction(x)
    use = choose(delta,score,half,skew)
    before = previous.choose(delta,previous.direction(x),half,skew)
    def label(flag):
        return CONTROLS[0 if flag else 1]
    center = med+(blend if use else reg)
    result.update(previous.prior.prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='rank',chosen=label(use),previous_choice=label(before),training=source,
                  omitted=omit,score=score,blend_minus_regularized_pp=delta)
    return result
