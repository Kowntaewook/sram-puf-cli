"""Asymmetric, sample-only extension to the blend48 finite-frame intervals."""

import argparse
import csv
import json
import sys
from pathlib import Path
from statistics import fmean, median, stdev

import blend48 as prior
from flex48 import PREFIX, frame, schedule

OUT = Path(__file__).resolve().parents[1] / "results/upper48"
VIEWS = (
    "overall",
    "cells",
    "savings",
    "cost",
    "changes",
    "widths",
    "events",
    "diagnosis",
    "detector",
    "signals",
)


def factors(total, n, b, ratio, typical, maximum, second, mid, eligible=True):
    """Scalar and batch interface. Order statistics are standardized with the sample SD."""
    flag = eligible & (second <= 1.5) & (mid > 0.2) & (ratio < 0.8)
    fraction = (b - 3) / (total - 3)
    lower = (
        1
        - 0.05 * eligible
        - 0.06 * (eligible & (maximum <= 2.0) & (typical < 0.375))
        - 0.12 * (eligible & (ratio < 0.65) & (b > n))
    )
    upper = 1 - 0.20 * (eligible & (mid < 0.1))
    return flag, lower, upper, 0.20 * (1 - fraction) ** 2


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(blend_width_pp=out["width_pp"], upper_alert=None, lower_margin_pp=None, upper_margin_pp=None)
    if out["status"] != "estimated":
        return out
    point = out["estimate_pct"]
    h = out["multiplier"] * out["se_pp"]
    n, b = PREFIX[target], out["boards"]
    total = sum(sizes)
    lo = hi = h
    if total >= 48 and len(sizes) >= 3 and b < total:
        profile = prior.profile(rows, len(sizes))
        between, pool = prior.old.components(sizes, rows)
        if profile is not None and pool > 0:
            scores = sorted(fmean(row["pairs_pct"]) for row in rows)
            center, sd = fmean(scores), stdev(scores)
            maximum, second, mid = ((q - center) / sd for q in (scores[-1], scores[-2], median(scores)))
            flag, left, right, extra = factors(total, n, b, between / pool, profile[0], maximum, second, mid)
            unguarded = h * (1 - out["cut"]) / (1 - out["cut"] + out["guard"])
            lo = unguarded * (left - 0.15 * flag)
            hi = h * (right + extra * flag)
            out.update(upper_alert=flag, second_z=second, median_z=mid, variance_ratio=between / pool)
    low, high = max(0.0, point - lo), min(100.0, point + hi)
    out.update(
        lower_pct=low,
        upper_pct=high,
        width_pp=high - low,
        lower_margin_pp=point - low,
        upper_margin_pp=high - point,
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
    keys = ("panel", "source", "group", "repeat", "scenario", "phase", "method", "stop")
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
