"""Calibrate the sample mean from a recurring group of low scores."""

import csv
from functools import cache
from math import fsum, isfinite
from statistics import fmean, median

import order48 as prior
from boot import PAIRS

OUT = prior.OUT.parent / "band48"
VIEWS = (
    "summary",
    "precision",
    "cells",
    "pairs",
    "overlap",
    "diagnosis",
    "effects",
    "zoom",
    "contrast",
    "ablation",
    "cost",
    "history",
    "bills",
    "m3",
    "transfer",
    "ratios",
    "support",
    "supplement",
    "changes",
    "references",
)
LOW, HIGH = 0.25, 0.50
SUPPORT = 3
VOTES = 12
PROMINENCE = 0.01
INCIDENT = tuple(tuple(i for i, pair in enumerate(PAIRS) if j in pair) for j in range(9))


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown report.")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


@cache
def ratios(scheme):
    if scheme not in prior.SCHEMES:
        raise ValueError("Choose one training window.")
    (row,) = [r for r in read("ratios") if r["scheme"] == scheme]
    result = tuple(float(row[k]) for k in ("mean_ratio", "median_ratio"))
    if not all(isfinite(r) and r > 0 for r in result):
        raise ValueError("Invalid calibration.")
    return result


def vote(row, sign):
    """One vote per board, with no vote on tied or nearly flat profiles."""
    values = [sign * fmean(row[i] for i in group) for group in INCIDENT]
    top = max(values)
    if top - median(values) <= PROMINENCE or sum(top - x < 1e-12 for x in values) != 1:
        return None
    return values.index(top)


def estimate(rows, sign, slots, total, weights):
    votes = [vote(p, sign) for p in rows]
    count = max(votes.count(j) for j in range(9))
    robust = count >= VOTES
    origin = min(sign * x for p in rows for x in p)
    core = [sign * (median(p) if robust else fmean(p)) - origin for p in rows]
    band = [x for x in core if LOW < x < HIGH]
    if len(band) < SUPPORT:
        return None, count, len(band)
    residual = 0.0
    if robust:
        delta = [sign * (fmean(p) - median(p)) for p in rows]
        rest = [v for j, v in enumerate(delta, 1) if j not in slots]
        residual = fsum(delta[j - 1] for j in slots) / total + (1 - len(slots) / total) * fmean(rest)
    return (
        sign * (origin + weights[int(robust)] * fmean(band) + residual),
        count,
        len(band),
    )


def calculate(data, total, target, stop, *, scheme):
    out = prior.calculate(data, total, target, stop, scheme=scheme)
    out.update(method="band48", band_used=False, order48_pct=out["verification_pct"])
    if not out["adjusted"]:
        return out
    rows = [r["pairs_pct"] for r in data["prefix"]]
    sign = prior.prior.direction([fmean(p) for p in rows])
    slots = out["selected_slots"] if stop == 36 else []
    raw, votes, size = estimate(rows, sign, slots, total, ratios(scheme))
    out.update(peak_votes=votes, band_size=size)
    if raw is None:
        return out
    point = min(out["upper_pct"], max(out["lower_pct"], raw))
    out.update(
        band_used=True,
        choice="band_median" if votes >= VOTES else "band_mean",
        clipped=raw != point,
        point_boards=len(rows),
        verification_pct=point,
        interval_shift_pp=out["conditional_center_pct"] - point,
        scope_note="Single-window calibration. All paid boards contribute to screening. The interval and invoice are unchanged.",
    )
    return out


if __name__ == "__main__":
    prior.main(views=VIEWS, reader=read, calculator=calculate, description=__doc__)
