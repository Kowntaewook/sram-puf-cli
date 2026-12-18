"""Choose one of two frozen XMC verification centers using only reserved observations."""
from math import fsum

import center48
import resilient48_method as prior
from resilient48_method import PANELS, PREFIX, guard, models, radius

OUT = prior.OUT.parent/'switch48'
CONTROLS = ('blend_transfer','regularized')
METHODS = (*CONTROLS,'switch','unguarded','neutral_skew')


def direction(x):
    """Signed score from the same 96 features as the two centers (no error column)."""
    return 7.75-400*x[12]+x[6]+2*x[61]+3*(x[22]-x[74])


def choose(delta,score,half,skew):
    """Select blend for a supported shift. Shared by scalar CLI and array replay."""
    aligned = ((delta>0)&(score>.30)) | ((delta<0)&(score<-.30))
    safe = (abs(delta)<=.20*half)&(abs(skew+.20)<=.08)
    return aligned & safe


def calculate(data,total,target,stop,source,omit='none'):
    if source not in PANELS or omit not in models()[source]:
        raise ValueError('Specify a training year and at most one known missing training window.')
    result = center48.calculate(data,total,target,stop)
    med,x = guard.features(data['prefix'],stop,target)
    params = models()[source][omit]
    blend,reg = [fsum(v*w for v,w in zip(x,params[m],strict=True)) for m in CONTROLS]
    half = radius(x,PREFIX[target])
    score = direction(x)
    use_blend = choose(blend-reg,score,half,params['blend_transfer'][61])
    center = med+(blend if use_blend else reg)
    result.update(prior.prior.old.old.base.base.summarize(center,center-half,center+half),
                  method='switch',chosen=CONTROLS[0 if use_blend else 1],
                  training=source,omitted=omit,score=score,blend_minus_regularized_pp=blend-reg)
    return result
