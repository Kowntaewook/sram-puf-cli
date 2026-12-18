"""Follow-up transfer estimator. The unmodified methods remain in paired48_method."""
from math import fsum

import center48
import paired48_method as rule

# Training-panel maxima after normalizing to 24 boards. See blend_calibration.csv.
BASE = {'XMC2015': {0.2:.14,0.3:.15,0.4:.17,0.5:.17},
        'XMC2016': {0.2:.14,0.3:.155,0.4:.17,0.5:.17}}


def allowance(mass,third):
    return rule.prior.clip(mass-.23*third-.10,0.,.05)


def blend(a,b):
    return .25*a+.75*b


def calculate(data,total,target,stop,source):
    if source not in rule.PANELS:
        raise ValueError('The blended method requires a training year.')
    result = center48.calculate(data,total,target,stop)
    med,x = rule.guard.features(data['prefix'],stop,target)
    def shift(b):
        return fsum(v*w for v,w in zip(x,b,strict=True))
    center = med+blend(shift(rule.old.models()[source]['small']),shift(rule.models()[source]))
    half = BASE[source][target]+allowance(x[77]-x[78],x[61])
    result.update(rule.prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='blend_transfer',training=source)
    return result
