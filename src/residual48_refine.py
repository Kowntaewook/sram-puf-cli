"""XMC-only follow-up, chosen using first-stage XMC moments after seeing gap increases.

Freeze the slope and intercept below for both years and all base refits before the
second replay. Reuse the original comparison and early fallback, with distinct
draws and separate outputs. No change to the independent hardware protocol.
"""
import residual48_method as rule

SEEDS = dict(fresh=20301011,confirm=20301021)
TAIL = dict(fresh=20301031,confirm=20301041)


def scale(delta,half):
    return rule.clip(1.25*delta+.001,-.25*half,.25*half)


def calculate(data,total,target,stop,source,omit='none'):
    result = rule.calculate(data,total,target,stop,source,omit)
    result['method'] = 'refined'
    if not result['fallback']:
        _,x = rule.guard.features(data['prefix'],stop,target)
        half = rule.baseline.rank.radius(x,rule.PREFIX[target])
        adjustment = scale(result['adjustment_pp'],half)
        center = result['verification_pct'] + (adjustment-result['adjustment_pp'])
        result.update(rule.summarize(center,center-half,center+half),adjustment_pp=adjustment)
    return result
