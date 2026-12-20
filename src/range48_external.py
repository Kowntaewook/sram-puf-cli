"""Observed frequency adjustments and intervals for external mismatch scores."""

import csv
from functools import cache
from math import isfinite
from statistics import fmean, pstdev

import robust48_external as previous
from portable48_method import summarize
from range48_design import OUT

CUTS = (0.1, 1, 2, 2.5, 3, 3.5, 4, 5, 5.5, 6, 6.5, 7, 8, 8.5, 9, 10, 12)
COMMON = ((0.2, 48), (0.3, 48), (0.4, 36), (0.4, 48), (0.5, 24), (0.5, 36), (0.5, 48))
SIZE = 36


def features(p, data, positive):
    below, mean, sd, tail, reserved = data
    a = p - 3.7
    return (
        1 + 0 * p,
        -a,
        below[1] - 0.22,
        below[4] - below[1] - 0.26,
        below[14] - below[9] - 0.2,
        1 - below[14] - 0.025,
        mean - 3.7,
        sd - 2.85,
        tail - 0.1,
        positive(a - 0.30),
        positive(-a - 0.10),
        positive(a - 0.45),
        positive(a - 0.60),
        positive(-a - 0.30),
        *reserved,
        *(r - 0.5 for r in below),
    )


def observed(prefix, rest):
    obs = prefix + rest

    def cdf(c):
        return fmean(y < c for y in prefix)

    low, middle, high, top = [cdf(c) for c in (1, 3, 6, 9)]
    return (
        [fmean(v < c for v in obs) for c in CUTS],
        fmean(obs),
        pstdev(obs),
        fmean(max(0, v - 9) for v in obs),
        (low - 0.22, middle - low - 0.26, top - high - 0.2, 1 - top - 0.025, float(top == 1)),
    )


# Retain the old interval midpoint. Avoid inferring a new center from the corrected point.
CAP = 0.04
TRIM = dict(zip(COMMON, (0.018, 0.020, 0.015, 0.025, 0.025, 0.030, 0.035), strict=True))


@cache
def parameters():
    result = {}
    with (OUT / "parameters.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            key = r["scheme"], r["omitted"], float(r["target"]), int(r["stop"])
            w = tuple(float(r[f"w{i}"]) for i in range(SIZE))
            if key in result or key[2:] not in COMMON or not all(map(isfinite, w)):
                raise ValueError("Invalid range calibration")
            result[key] = w
    if any(("full", "none", t, k) not in result for t, k in COMMON):
        raise ValueError("Missing full calibration.")
    return result


def calculate(data, total, target, stop):
    result = previous.calculate(data, total, target, stop, followup=True)
    base = result["verification_pct"]
    mid = result["conditional_center_pct"]
    trim = TRIM.get((target, stop), 0.0)
    point = base
    if trim:
        prefix = [fmean(r["pairs_pct"]) for r in data["prefix"]]
        obs = observed(prefix, data["continuation_pct"])
        x = features(base, obs, lambda v: max(0, v))
        weights = parameters()["full", "none", target, stop]
        delta = sum(a * b for a, b in zip(x, weights, strict=True))
        point = min(100.0, max(0.0, base + min(CAP, max(-CAP, delta))))
    result.update(
        summarize(point, result["lower_pct"] + trim, result["upper_pct"] - trim),
        method="range",
        scope_note="Exploratory AuthentiMem calibration. Intervals keep the prior robust midpoint.",
        robust_pct=base,
        change_from_robust_pp=point - base,
        interval_shift_pp=mid - point,
        half_reduction_pp=trim,
        calibration="bounded_adjustment",
    )
    for field in ("guard", "natural", "margin"):
        col = f"change_from_{field}_pp"
        result[col] += point - base
    return result


def fraction(t, k):
    return 1 / 3 if (t, k) == (0.5, 48) else 0.5


def balanced(data, total, target, stop):
    result = calculate(data, total, target, stop)
    base = result["robust_pct"]
    before = result["verification_pct"]
    point = base + fraction(target, stop) * (before - base)
    result.update(
        method="balanced",
        range_pct=before,
        verification_pct=point,
        change_from_robust_pp=point - base,
        interval_shift_pp=result["conditional_center_pct"] - point,
        calibration="attenuated_adjustment",
    )
    for m in ("guard", "natural", "margin"):
        result[f"change_from_{m}_pp"] += point - before
    return result
