"""A final 2.5 percent reduction of the previous XMC interval."""

import taper48_method as prev
from portable48_method import summarize

OUT = prev.OUT.parent / "margin48"
SCALE = 0.975


def calculate(data, total, target, stop, source, omit="none"):
    out = prev.calculate(data, total, target, stop, source, omit)
    center = out["verification_pct"]
    h = SCALE * out["width_pp"] / 2
    out.update(
        summarize(center, center - h, center + h),
        method="margin",
        width_scale=prev.FACTOR * SCALE,
        relative_to_taper=SCALE,
    )
    return out
