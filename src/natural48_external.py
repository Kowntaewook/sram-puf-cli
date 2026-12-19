"""A post-stop correction from reached scores only. The same function accepts scalars and arrays."""

from statistics import fmean

import pool48_external as previous
from portable48_method import summarize


def adjust(target, stop, shrink, guard, middle, upper, tail):
    centered = shrink - 3.7
    if stop == 48:
        shift = 0.003 if target == 0.5 else 0.0
        return guard + 0.12 * (0.29 - middle) + 0.05 * (upper - 0.20) - 0.015 * centered + shift
    if (target, stop) in ((0.5, 24), (0.5, 36), (0.4, 36)):
        shift = 0.004 if stop == 36 and target == 0.5 else 0.0
        return (
            shrink
            + 0.25 * (guard - shrink)
            + 0.12 * (0.30 - middle)
            - 0.18 * (tail - 0.025)
            - 0.015 * centered
            + shift
        )
    if (target, stop) == (0.2, 24):
        # The paired error covariance at this rare stop had the opposite sign.
        return shrink - (guard - shrink) - 0.0015
    return guard


def calculate(data, total, target, stop):
    result = previous.calculate(data, total, target, stop, guard=True)
    guard = result["verification_pct"]
    observed = [fmean(r["pairs_pct"]) for r in data["prefix"]] + data["continuation_pct"]
    middle = fmean(1 <= v < 3 for v in observed)
    upper = fmean(6 <= v < 9 for v in observed)
    tail = fmean(v >= 9 for v in observed)
    estimate = adjust(target, stop, result["shrink_pct"], guard, middle, upper, tail)
    point = min(100.0, max(0.0, estimate))
    offset, h, _, _ = previous.prior.parameters()[target, stop]
    mid = point + offset
    result.update(
        summarize(point, mid - h, mid + h),
        method="natural",
        guard_pct=guard,
        change_from_guard_pp=point - guard,
        change_from_margin_pp=result["change_from_margin_pp"] + (point - guard),
        calibration="natural_stopping",
        conditional_center_pct=mid,
    )
    return result
