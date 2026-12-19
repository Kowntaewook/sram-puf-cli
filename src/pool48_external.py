"""Shared adjustments across stops and three fitted disagreement slopes."""

import csv
from functools import cache
from math import isfinite
from statistics import fmean

import margin48_external as prior
from pool48_design import CELLS, OUT
from portable48_method import summarize
from shrink48_external import anchor, residual


def adjustment(t, k, taper, low, middle, upper, tail, mean):
    """Centered fractions and mean in margin48 design order. Tail and taper are raw."""
    p = taper - 3.7
    if k == 48 or (t, k) == (0.5, 36):
        shift = 0.005 if (t, k) == (0.5, 48) else 0.010
        return shift + 0.005 * p - 0.15 * low + 0.14 * middle + 0.025 * upper - 0.02 * mean
    if (t, k) == (0.2, 36):
        return -0.044 - 0.045 * p - 0.10 * low + 0.15 * middle + 0.03 * upper - 0.15 * tail + 0.02 * mean
    if k == 24 and t <= 0.3:
        shift = -0.008 if t == 0.3 else 0.002
        return shift + 0.10 * p - 0.08 * low - 0.22 * middle + 0.04 * upper + 0.56 * tail - 0.08 * mean
    return -0.035 + 0.0375 * p - 0.60 * low - 0.3375 * middle + 0.2625 * upper + 0.975 * tail - 0.15 * mean


@cache
def parameters():
    result = {}
    with (OUT / "parameters.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = float(row["target"]), int(row["stop"])
            weights = tuple(float(row[f"w{i}"]) for i in range(3))
            if key in result or not all(map(isfinite, weights)):
                raise ValueError("Invalid residual parameters.")
            result[key] = weights
    if set(result) != set(CELLS):
        raise ValueError("Incomplete stop calibration.")
    return result


def guarded(t, k, taper, shrink, pool):
    """Second frozen rule. All inputs are clipped estimates from the same measurements."""
    centered = taper - 3.7
    if k == 48 or (t, k) == (0.5, 36):
        return shrink + 0.8 * (pool - shrink) + 0.002 - 0.013 * centered
    if (t, k) == (0.2, 36):
        return pool + 0.002
    if k == 24 and t == 0.2:
        return shrink + 0.25 * (pool - shrink) + 0.005 * centered
    weight = 0.7 if (t, k) == (0.3, 24) else 1.0
    return shrink + weight * (pool - shrink) + 0.012 * centered


def calculate(data, total, target, stop, guard=False):
    args = data, total, target, stop
    result = prior.calculate(*args)
    margin = result["verification_pct"]
    taper = prior.previous.calculate(*args)["verification_pct"]
    joint, stable = [
        prior.previous.previous.calculate(*args, m)["verification_pct"] for m in ("joint", "stable")
    ]
    obs = [fmean(r["pairs_pct"]) for r in data["prefix"]] + data["continuation_pct"]
    middle = fmean(1 <= v < 3 for v in obs)
    upper = fmean(6 <= v < 9 for v in obs)
    candidates = taper, margin, joint, stable
    base = anchor(target, stop, *candidates, middle, upper)
    delta = adjustment(
        target,
        stop,
        taper,
        fmean(v < 1 for v in obs) - 0.2,
        middle - 0.3,
        upper - 0.2,
        fmean(v >= 9 for v in obs),
        fmean(obs) - 3.7,
    )
    point = min(100.0, max(0.0, base + delta + residual(parameters()[target, stop], *candidates)))
    if guard:
        from shrink48_external import parameters as previous

        old = min(100.0, max(0.0, base + residual(previous()[target, stop], *candidates)))
        result.update(shrink_pct=old, pool_pct=point)
        point = min(100.0, max(0.0, guarded(target, stop, taper, old, point)))
    offset, h, _, _ = prior.parameters()[target, stop]
    mid = point + offset
    result.update(
        summarize(point, mid - h, mid + h),
        method="guard" if guard else "pool",
        shared_change_pp=delta,
        conditional_center_pct=mid,
        anchor_pct=base,
        change_from_margin_pp=point - margin,
        calibration="shared_bands_three_slopes",
    )
    return result
