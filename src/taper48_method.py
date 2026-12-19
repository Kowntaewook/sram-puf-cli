"""Keep the scaled XMC estimate intact and adjust only its reported interval."""

import joint48_method as joint
from portable48_method import summarize

OUT = joint.OUT.parent / 'taper48'
FACTOR = 0.94


def calculate(data, total, target, stop, source, omit='none'):
    out = joint.calculate(data, total, target, stop, source, omit, scaled=True)
    point = out['verification_pct']
    half = FACTOR * out['width_pp'] / 2
    out.update(summarize(point, point - half, point + half), method='taper', width_scale=FACTOR)
    return out
