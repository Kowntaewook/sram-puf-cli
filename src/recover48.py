"""Asymmetric intervals with separate thresholds for upper protection and alerts."""

import argparse
import csv
import json
import sys
from functools import lru_cache
from pathlib import Path
from statistics import fmean, median, stdev, variance

import flex48
import radius48
import recall48 as prior
from duet48 import INDEX
from flex48 import PREFIX, frame, schedule

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/recover48"
MODEL = ROOT / "validation/recover48.json"
VIEWS = (
    "overall",
    "cells",
    "cost",
    "savings",
    "summary",
    "changes",
    "signals",
    "detector",
    "cohorts",
    "losses",
    "sparse",
    "transfer",
)
FIELDS = [
    "missing",
    "center",
    "top",
    "second",
    "third",
    "fourth",
    "outside",
    "mid",
    "var",
    "ratio",
    "peak",
    "ag",
    "zeros",
    "relative",
    "excess",
    "spread",
    "delta",
    "n",
]
# Multiples of the original pooled standard error, indexed by actual paid count.
LIMITS = {24: (0.62, 0.85, 0.25), 30: (0.60, 0.85, 0.35), 36: (0.77, 1.28, 0.87), 48: (1.10, 1.50, 1.90)}
BUFFER = 0.02
ALARM = 0.50
MIN_SPREAD = 0.18
MAX_SPREAD = 1.05


@lru_cache(maxsize=1)
def models():
    obj = json.loads(MODEL.read_text())
    if obj["fields"] != FIELDS:
        raise ValueError("Unexpected feature order")
    return obj["models"]


def tree_sum(model, x):
    total, trees = model
    for nodes in trees:
        i = 0
        while nodes[i][0] >= 0:
            field, value, left, right = nodes[i]
            i = left if x[field] <= value else right
        total += nodes[i][1]
    return total


def features(sizes, rows, t, point):
    n = PREFIX[t]
    scores = [fmean(row["pairs_pct"]) for row in rows]
    labs = [r["group"] for r in rows]
    avg, sd = fmean(scores), stdev(scores)
    z = [(x - avg) / sd for x in scores]
    groups = [[v for v, j in zip(z, labs, strict=True) if j == g] for g in range(len(sizes))]
    g = max(range(len(sizes)), key=lambda j: variance(groups[j]))
    group = groups[g]
    high = sorted(group, reverse=True) + [-50.0] * 4
    ref = fmean(x for x, j in zip(scores, labs, strict=True) if j != g)
    if ref <= 0:
        return None
    rel = [x / ref for x, j in zip(scores, labs, strict=True) if j == g]
    between, pool = radius48.components(sizes, rows)
    offsets = [
        [fmean(row["pairs_pct"][j] for j in ids) - x for ids in INDEX]
        for row, x in zip(rows[:n], scores[:n], strict=True)
    ]

    def peak(part):
        return max((fmean(c) for c in zip(*part, strict=True)), default=0.0) / sd

    x = [
        sizes[g] - len(group),
        fmean(group),
        *high[:4],
        max(v for v, j in zip(z, labs, strict=True) if j != g),
        median(z),
        variance(group),
        between / pool,
        peak(offsets),
        peak([r for r, j in zip(offsets, labs[:n], strict=True) if j == g]),
        rel.count(0.0),
        fmean(rel),
        sum(max(0.0, r - 0.9) for r in rel),
        sd / ref,
        (point - avg) / sd,
        n,
    ]
    return [round(v, 8) for v in x]


def margins(b, pred, guard, se, floor, maximum=max):
    low, high, boost = LIMITS[b]
    left = maximum(maximum(0.25, low - pred) * se, floor)
    right = maximum(0.25, high + pred + boost * guard) * se
    return left, right


def estimate(sizes, target, seed, rows):
    from math import exp

    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    b = out["boards"]
    out.update(
        recall48_width_pp=out["width_pp"],
        recall48_alert=out["upper_alert"],
        risk_score=None,
        upper_buffer=None,
        offset_se=None,
        interval_se_pp=None,
        lower_floor_pp=None,
    )
    if b not in LIMITS or out["raw_alert"] is None:
        return out
    point = out["estimate_pct"]
    x = features(sizes, rows, target, point)
    if x is None or not MIN_SPREAD <= x[FIELDS.index("spread")] <= MAX_SPREAD:
        return out
    offset, risk = models()[str(b)]
    pred = tree_sum(offset, x)
    score = 1 / (1 + exp(-tree_sum(risk, x)))
    guard = score >= BUFFER
    se = flex48.estimate(sizes, target, seed, rows)["se_pp"]
    floor = 0.0
    if b == 48 and out["lower_cut"] == 0.32 and pred <= 0:
        floor = prior.prior.estimate(sizes, target, seed, rows)["lower_margin_pp"]
    left, right = margins(b, pred, guard, se, floor)
    lo, hi = max(0.0, point - left), min(100.0, point + right)
    out.update(
        risk_score=score,
        upper_buffer=guard,
        offset_se=pred,
        interval_se_pp=se,
        lower_floor_pp=floor,
        alert_enabled=True,
        upper_alert=score >= ALARM,
        lower_cut=None,
        upper_cut=None,
        lower_pct=lo,
        upper_pct=hi,
        lower_margin_pp=point - lo,
        upper_margin_pp=hi - point,
        width_pp=hi - lo,
    )
    return out


def read(name):
    if name not in VIEWS:
        raise ValueError("Unknown view.")
    with (OUT / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_mutually_exclusive_group()
    cmd.add_argument("--schedule", action="store_true")
    cmd.add_argument("--input")
    cmd.add_argument("--view", choices=VIEWS)
    parser.add_argument("--sizes", type=int, nargs="+")
    parser.add_argument("--seed", type=int)
    parser.add_argument("--pilot", type=float, nargs=3)
    parser.add_argument("--target", type=float, choices=tuple(PREFIX))
    parser.add_argument("--format", choices=("table", "csv", "json"), default="table")
    keys = ("panel", "source", "group", "repeat", "scenario", "phase", "method", "stop", "boards", "cohort")
    for k in keys:
        parser.add_argument("--" + k)
    options = parser.parse_args()
    try:
        if options.schedule or options.input is not None:
            if options.seed is None or not options.sizes or options.target is None:
                parser.error("Use --sizes, --seed and --target for measurements.")
            if options.schedule:
                output = schedule(options.sizes, options.target, options.seed, options.pilot)
            else:
                raw = sys.stdin.read() if options.input == "-" else Path(options.input).read_text()
                output = estimate(options.sizes, options.target, options.seed, json.loads(raw))
            print(json.dumps(output, indent=2, allow_nan=False))
            return
        if options.sizes or options.seed is not None or options.pilot:
            parser.error("Choose --schedule or --input for measurements.")
        filters = {k: str(getattr(options, k)) for k in (*keys, "target") if getattr(options, k) is not None}
        rows = [r for r in read(options.view or "overall") if all(r.get(k) == v for k, v in filters.items())]
        if not rows:
            parser.error("No matching rows.")
        if options.format == "csv":
            writer = csv.DictWriter(sys.stdout, list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
            return
        import external51 as cli

        values = [{k: cli.typed(v) for k, v in row.items()} for row in rows]
        if options.format == "json":
            print(json.dumps(values, allow_nan=False, indent=2))
            return
        lines = [
            list(rows[0]),
            *[
                [f"{v:.6g}" if isinstance(v, float) else "-" if v is None else str(v) for v in row.values()]
                for row in values
            ],
        ]
        widths = [max(map(len, col)) for col in zip(*lines, strict=True)]
        for row in lines:
            print("  ".join(v.ljust(w) for v, w in zip(row, widths, strict=True)).rstrip())
    except (OSError, ValueError, OverflowError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
