"""External mismatch estimation. The CLI only needs the frozen full calibration."""

import csv
from functools import cache
from math import isfinite
from statistics import fmean, pstdev

import natural48_external as previous
from portable48_method import summarize
from robust48_design import OUT

RARE = ((0.2, 24), (0.2, 36), (0.3, 24), (0.3, 36), (0.4, 24))
CUTS = (1, 2.75, 3, 6, 6.5, 8, 8.5, 9, 9.5)
KNOTS = (6, 8, 9)
SIZE = 22


def terms(natural, below, excess, mean, sd):
    """The scalar and vector implementations use the same 22 features."""
    a, b, c, d, e, f, g, h, i = below
    low = a - 0.23
    middle = c - a - 0.27
    level = natural - 3.7
    spread = sd - 2.8
    return (
        1 + 0 * level,
        low,
        middle,
        h - d - 0.2,
        1 - h - 0.025,
        mean - 3.7,
        spread,
        excess[2] - 0.08,
        level,
        low**2,
        middle**2,
        level**2 - 0.04,
        spread**2 - 0.21,
        low * spread,
        low * level + 0.01,
        b - 0.48,
        e - 0.81,
        f - 0.94,
        g - 0.96,
        i - 0.97,
        excess[0] - 0.41,
        excess[1] - 0.14,
    )


def correction(t, k, x, weights):
    if (t, k) in RARE:
        return weights[2 * SIZE + RARE.index((t, k))]
    start = 0 if k == 48 else SIZE
    return sum(a * b for a, b in zip(x, weights[start : start + SIZE], strict=True))


@cache
def parameters(followup=False):
    folder = OUT / "followup" if followup else OUT
    table = {}
    with (folder / "parameters.csv").open(newline="") as src:
        for r in csv.DictReader(src):
            key = r["scheme"], r["omitted"]
            w = tuple(float(r[f"w{i}"]) for i in range(2 * SIZE + len(RARE)))
            if key in table or not all(map(isfinite, w)):
                raise ValueError("Invalid score calibration.")
            table[key] = w
    return table


def damp(natural, zero, t, k, followup):
    if followup and (t, k) in RARE and t >= 0.3:
        return natural
    return 0.75 * natural + 0.25 * zero


def calculate(data, total, target, stop, *, followup=True):
    args = data, total, target, stop
    result = previous.calculate(*args)
    obs = [fmean(r["pairs_pct"]) for r in data["prefix"]] + data["continuation_pct"]
    natural = result["verification_pct"]
    below = [fmean(v < c for v in obs) for c in CUTS]
    x = terms(natural, below, [fmean(max(0, v - c) for v in obs) for c in KNOTS], fmean(obs), pstdev(obs))
    # Suppress the final fitted disagreement slopes, retaining the fixed base.
    anchor = result["anchor_pct"]
    fixed = anchor + result["shared_change_pp"]
    taper = previous.previous.prior.previous.calculate(*args)["verification_pct"]

    def clip(v):
        return min(100.0, max(0.0, v))

    guard = clip(previous.previous.guarded(target, stop, taper, clip(anchor), clip(fixed)))
    zero = clip(
        previous.adjust(
            target, stop, clip(anchor), guard, below[2] - below[0], below[7] - below[3], 1 - below[7]
        )
    )
    damped = damp(natural, zero, target, stop, followup)
    point = clip(damped + correction(target, stop, x, parameters(followup)["full", "none"]))
    mid = point + result["interval_shift_pp"]
    h = previous.previous.prior.parameters()[target, stop][1]
    result.update(
        summarize(point, mid - h, mid + h),
        method="robust",
        natural_pct=natural,
        damped_pct=damped,
        change_from_natural_pp=point - natural,
        change_from_guard_pp=point - result["guard_pct"],
        change_from_margin_pp=result["change_from_margin_pp"] + point - natural,
        calibration="augmented" if followup else "penalized_score_adjustment",
        conditional_center_pct=mid,
    )
    return result
