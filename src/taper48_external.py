"""External recalibration. All prediction inputs are observed before invoicing."""

import csv
from functools import cache
from math import isfinite, sqrt
from statistics import fmean, pstdev

import center48
import joint48_external as previous
from strata48_method import summarize
from taper48_method import OUT

ROLLBACK = ((0.4, 36), (0.3, 24))
COHORTS = {**previous.COHORTS, "challenge": ("low12_middle6_upper2", "low2_middle6_upper12")}
CHANGES = tuple(name for group in COHORTS.values() for name in group)
BOUNDARIES = (1, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 9)
CELLS = previous.CELLS


def features(point, base, mean, spread, cuts, prefix, tail, late, triple_gap, triple_rms):
    """Shared scalar and vector features. No chip counts, label or mixture identifier."""
    low, middle, upper = cuts[0], cuts[3] - cuts[0], cuts[-1] - cuts[7]
    return (
        1.0,
        point - 3.7,
        base - point,
        mean - 3.7,
        spread - 2.8,
        *cuts,
        *prefix,
        tail,
        late - mean,
        triple_gap,
        triple_rms,
        low**2,
        middle**2,
        upper**2,
        low * middle,
        low * upper,
        middle * upper,
        abs(low - 0.2),
        abs(middle - 0.3),
        abs(upper - 0.2),
    )


@cache
def parameters():
    values = {}
    with (OUT / "parameters.csv").open(newline="") as src:
        for row in csv.DictReader(src):
            key = float(row["target"]), int(row["stop"])
            h = float(row["half_pp"])
            weights = tuple(float(row[f"w{j}"]) for j in range(90))
            if key in values or h <= 0 or not all(map(isfinite, (h, *weights))):
                raise ValueError("Invalid calibration row.")
            values[key] = h, weights
    if set(values) != set(CELLS):
        raise ValueError("Incomplete calibration.")
    return values


def more(obs, y, z):
    def below(a, c):
        return fmean(v < c for v in a)

    low = below(obs, 1)
    mid = below(obs, 3) - low
    top = below(obs, 9) - below(obs, 6)
    hi = 1 - below(y, 9)
    bottom = below(y, 1)
    m = below(y, 3) - bottom
    h = below(y, 9) - below(y, 6)
    return [
        bottom,
        low * hi,
        mid * hi,
        top * hi,
        hi * hi,
        hi * bottom,
        hi * m,
        hi * h,
        *(below(y, c) for c in (2.2, 2.4, 2.6, 2.8, 3.2, 3.4, 3.6, 3.8, 4.5, 5.5, 6.5, 7.5, 8.5, 10, 11)),
        *(fmean(max(0, v - c) for v in y) for c in (2, 3, 4, 5, 6, 7, 8, 10, 11)),
        max(y),
        max(z),
        pstdev(y),
        pstdev(z),
        fmean(z) - fmean(y),
        below(y, 0.01),
        below(y, 0.05),
        below(y, 0.1),
        below(z, 1),
        below(z, 3),
        *(below(obs, c) for c in (1.5, 2.25, 2.75, 3.25, 3.75, 4.5, 5.5, 6.5, 7.5, 8.5)),
        bottom * bottom,
        h * h,
        m * m,
        bottom * m,
        bottom * h,
        m * h,
    ]


def correction(y, z, point, base, t, k):
    if len(z) != k or len(y) != previous.PREFIX[t]:
        raise ValueError("Use all reserved scores and only reached triples.")
    obs = y + z[len(y) :]
    gap = [a - b for a, b in zip(z, y, strict=False)]
    terms = features(
        point,
        base,
        fmean(obs),
        pstdev(obs),
        [fmean(v < c for v in obs) for c in BOUNDARIES],
        [fmean(v < c for v in y) for c in (3, 6, 9)],
        fmean(max(0, v - 9) for v in y),
        fmean(obs[24:] or obs),
        fmean(gap),
        sqrt(fmean(d * d for d in gap)),
    )
    h, beta = parameters()[t, k]
    delta = sum(w * x for w, x in zip(beta, (*terms, *more(obs, y, z)), strict=True))
    return min(100.0, max(0.0, point + delta)), h


def calculate(data, total, target, stop):
    result = previous.calculate(data, total, target, stop, "joint")
    base = previous.calculate(data, total, target, stop, "stable")["verification_pct"]
    rows = data["prefix"]
    boot = center48.rule.boot

    def triple(row):
        col = boot.INDEX[tuple(sorted(i - 1 for i in row["triple"]))]
        return sum(row["pairs_pct"][j] for j in boot.TRIPLE_PAIRS[col]) / 3

    y = [fmean(r["pairs_pct"]) for r in rows]
    z = [triple(r) for r in rows[:stop]] + data["continuation_pct"]
    point, h = correction(y, z, result["verification_pct"], base, target, stop)
    result.update(
        summarize(point, point - h, point + h),
        method="taper",
        conditional_center_pct=point,
        calibration="eight_compositions_separate_width_draws",
    )
    return result
