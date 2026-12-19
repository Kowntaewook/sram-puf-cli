"""A signed adjustment after stopping. Only the three disagreement slopes are fitted."""

import csv
from functools import cache
from math import isfinite
from statistics import fmean

import margin48_external as prior
from portable48_method import summarize
from shrink48_design import CELLS, OUT


def anchor(t, k, taper, margin, joint, stable, middle, upper):
    """Fixed pilot prior. The two band arguments are observed fractions."""
    if (t, k) == (0.2, 36):
        return (
            taper
            + 0.005
            - 0.02 * (taper - 3.9)
            + 0.04 * (middle - 0.55)
            - 0.25 * (taper - joint)
            + 0.30 * (taper - stable)
        )
    if k == 48 or (t, k) == (0.5, 36):
        shift = 0.005 if t == 0.5 else 0.010
        return margin + shift - 0.015 * (taper - 3.7) - 0.35 * (middle - 0.27) + 0.05 * (upper - 0.2)
    if k == 36:
        return margin + 0.010
    return margin - (0.010 if t <= 0.3 else 0.0)


def residual(weights, taper, margin, joint, stable):
    a, b, c = weights
    return a * (taper - joint) + b * (taper - stable) + c * (margin - taper)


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


def calculate(data, total, target, stop):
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
    point = min(100.0, max(0.0, base + residual(parameters()[target, stop], *candidates)))
    offset, h, _, _ = prior.parameters()[target, stop]
    mid = point + offset
    result.update(
        summarize(point, mid - h, mid + h),
        method="shrink",
        conditional_center_pct=mid,
        anchor_pct=base,
        change_from_margin_pp=point - margin,
        calibration="three_regularized_slopes",
    )
    return result
