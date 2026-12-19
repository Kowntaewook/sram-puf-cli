"""Post-stop external prediction with a separately calibrated interval midpoint."""

import csv
from functools import cache
from math import isfinite
from statistics import fmean, pstdev

import center48
import taper48_external as previous
from margin48_method import OUT
from portable48_method import summarize

COHORTS = {**previous.COHORTS, "extra": ("low3_middle14_upper3", "low9_middle2_upper9")}
CHANGES = tuple(name for group in COHORTS.values() for name in group)

CELLS = previous.CELLS


@cache
def parameters():
    values = {}
    with (OUT / "parameters.csv").open(newline="") as src:
        for row in csv.DictReader(src):
            cell = float(row["target"]), int(row["stop"])
            offset, h, symmetric = map(float, (row["shift_pp"], row["half_pp"], row["symmetric_pp"]))
            u = tuple(float(row[f"w{i}"]) for i in range(40))
            if cell in values or min(h, symmetric) <= 0 or not all(map(isfinite, (offset, h, symmetric, *u))):
                raise ValueError("Invalid calibration data.")
            values[cell] = (offset, h, symmetric, u)
    if set(values) != set(previous.CELLS):
        raise ValueError("Expected twelve stop calibrations.")
    return values


def features(y, z, t, k, base, joint, stable):
    if len(z) != k or len(y) != previous.previous.PREFIX[t]:
        raise ValueError("Use only reached triples and reserved chip scores.")
    obs = y + z[len(y) :]
    low = fmean(v < 1 for v in obs)
    mid = fmean(1 <= v < 3 for v in obs)
    high = fmean(6 <= v < 9 for v in obs)
    gap = base - joint
    return (
        1.0,
        gap,
        stable - joint,
        base - 3.7,
        low - 0.2,
        mid - 0.3,
        high - 0.2,
        fmean(v >= 9 for v in obs),
        pstdev(obs) - 2.8,
        fmean(obs) - 3.7,
        abs(gap),
        abs(low - 0.2),
        gap * low,
        gap * mid,
        gap * high,
        low**2,
        mid**2,
        high**2,
        low * mid,
        low * high,
        mid * high,
        fmean(v >= 9 for v in y),
        pstdev(y) - 2.8,
        fmean(y) - 3.7,
        *(fmean(v < c for v in y) for c in (2, 2.5, 3, 3.5, 4, 5, 6, 7, 8)),
        fmean(max(0, v - 9) for v in y),
        max(y),
        fmean(z) - fmean(y),
        fmean(v < 1 for v in y),
        fmean(v < 1 for v in z),
        fmean(v < 3 for v in z),
        pstdev(z),
    )


def calculate(data, total, target, stop):
    args = data, total, target, stop
    result = previous.calculate(*args)
    joint, stable = [previous.previous.calculate(*args, m)["verification_pct"] for m in ("joint", "stable")]
    base = result["verification_pct"]
    rows = data["prefix"]
    boot = center48.rule.boot

    def triple(row):
        col = boot.INDEX[tuple(sorted(i - 1 for i in row["triple"]))]
        return sum(row["pairs_pct"][j] for j in boot.TRIPLE_PAIRS[col]) / 3

    y = [fmean(r["pairs_pct"]) for r in rows]
    z = [triple(r) for r in rows[:stop]] + data["continuation_pct"]
    x = features(y, z, target, stop, base, joint, stable)
    offset, h, _, u = parameters()[target, stop]
    point = min(100.0, max(0.0, base + sum(v * c for v, c in zip(x, u, strict=True))))
    mid = point + offset
    result.update(
        summarize(point, mid - h, mid + h),
        method="margin",
        conditional_center_pct=mid,
        interval_shift_pp=offset,
        calibration="eight_compositions_shifted_interval",
    )
    return result
