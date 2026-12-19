"""Choose between two frozen post-stop point estimates without changing the schedule."""

import csv
from functools import cache
from math import isfinite
from statistics import fmean

import center48
import margin48_external as prior
from portable48_method import summarize
from select48_design import CELLS, OUT


@cache
def parameters():
    result = {}
    with (OUT / "parameters.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            cell = float(row["target"]), int(row["stop"])
            w = tuple(float(row[f"w{i}"]) for i in range(22))
            if cell in result or not all(map(isfinite, w)):
                raise ValueError("Invalid selection parameters.")
            result[cell] = w
    if set(result) != set(CELLS):
        raise ValueError("Incomplete set of decision rules.")
    return result


def decision(t, k, taper, margin, joint, stable, terms):
    # terms can be either scalars or arrays. Both use the same order and
    # stopping information. Multiplication by sign splits the two directions.
    d = margin - taper
    x = (taper, taper - joint, taper - stable, *terms[4:10], *terms[21:24], *terms[33:], d)
    a, b, *w = parameters()[t, k]
    pred = b + sum(c * v for c, v in zip(w, x, strict=True))
    return (d > 0) & (a + pred > 0) | (d < 0) & (a - pred > 0)


def calculate(data, total, target, stop):
    args = data, total, target, stop
    result = prior.calculate(*args)
    margin = result["verification_pct"]
    taper = prior.previous.calculate(*args)["verification_pct"]
    joint, stable = [
        prior.previous.previous.calculate(*args, m)["verification_pct"] for m in ("joint", "stable")
    ]
    boot = center48.rule.boot
    rows = data["prefix"]

    def triple(row):
        col = boot.INDEX[tuple(sorted(i - 1 for i in row["triple"]))]
        return sum(row["pairs_pct"][j] for j in boot.TRIPLE_PAIRS[col]) / 3

    y = [fmean(r["pairs_pct"]) for r in rows]
    z = [triple(r) for r in rows[:stop]] + data["continuation_pct"]
    terms = prior.features(y, z, target, stop, taper, joint, stable)
    apply = decision(target, stop, taper, margin, joint, stable, terms)
    point = margin if apply else taper
    offset, h, _, _ = prior.parameters()[target, stop]
    mid = point + offset
    result.update(
        summarize(point, mid - h, mid + h),
        method="select",
        conditional_center_pct=mid,
        correction_applied=apply,
        choice="margin" if apply else "taper",
        proposed_change_pp=margin - taper,
    )
    return result
