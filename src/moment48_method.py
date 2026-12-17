"""Deterministic center for the fixed XMC reservation, using all available pairs."""
from functools import lru_cache
import json
from math import fsum, log, sqrt
from pathlib import Path
from statistics import fmean, median, pstdev, pvariance

import center48
import tail48_method as prior

OUT = prior.OUT.parent/'moment48'
MODEL = Path(__file__).with_name('moment48.json')
PREFIX = prior.PREFIX
WIDTH = .90


@lru_cache(None)
def models():
    return json.loads(MODEL.read_text())


def profile(y, triples):
    """Location-free information from the 84 possible triples of one board."""
    v = pvariance(triples)
    sd = sqrt(v)
    return (median(triples)-y, max(triples)-y, min(triples)-y,
            fmean(abs(x-y) for x in triples), log(.02+sd), sd, v, v/(1+v),
            min(v, 1.), sqrt(v/(1+v)))


def terms(stop, target, gap, spread, g, mad, residual, simple, cross, second,
          typical_sd, interaction, shrunk_gap, shrunk_error):
    """Common scalar/vector terms. The remaining terms are means of board profiles."""
    signal = gap-.09-.7*residual
    limited = prior.clip(signal, -.4, .4)
    return (1., stop == 24, stop == 36, target, gap, spread, g, mad, residual,
            simple, cross, second, typical_sd, interaction, shrunk_gap, shrunk_error,
            limited, limited*g, limited*limited, signal*g, gap*g, limited*gap)


def features(rows, stop, target):
    y, z, profiles = [], [], []
    for row in rows:
        pairs = row['pairs_pct']
        scores = [(pairs[a]+pairs[b]+pairs[c])/3 for a,b,c in prior.old.boot.TRIPLE_PAIRS]
        col = prior.old.boot.INDEX[tuple(sorted(i-1 for i in row['triple']))]
        y.append(fmean(pairs))
        z.append(scores[col]-y[-1])
        profiles.append(profile(y[-1], scores))
    med = median(y)
    d = [x-med for x in y]
    q = list(zip(*profiles))
    sd, v = q[5:7]
    g = prior.clip(2-2*fsum(v)/(1+fsum(x*x for x in d)), -.7, 1.)
    def product(a, b):
        return fmean(x*y for x,y in zip(a,b))
    def shrink(a):
        return fmean(x/(1+w) for x,w in zip(a,v))
    residual = fmean(prior.old.weight(x,med,w)*err for x,w,err in zip(y,v,z))
    first = terms(stop, target, fmean(d), pstdev(y), g, fmean(map(abs,d)), residual,
                  fmean(z), product(d,z), product(z,z)-fmean(v), median(sd), product(d,sd),
                  shrink(d), shrink(z))
    return med, [*first, *map(fmean,q), *(product(d,u) for u in q[:5]),
                 *(product(z,u) for u in q[:5])]


def calculate(data, total, target, stop):
    # Validate the original plan, counts and actual stopping decisions before scoring.
    result = center48.calculate(data, total, target, stop)
    med, x = features(data['prefix'], stop, target)
    center = med+fsum(v*b for v,b in zip(x, models()['joint'], strict=True))
    half = WIDTH*result['width_pp']/2
    result.update(prior.old.old.base.base.summarize(center, center-half, center+half),
                  method='joint')
    return result
