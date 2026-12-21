"""Reduce excess coverage without changing the flex48 survey or its point estimate."""

import argparse
import csv
import json
import sys
from math import sqrt
from pathlib import Path
from statistics import fmean, variance

import flex48 as prior
from flex48 import PREFIX, schedule

OUT = Path(__file__).resolve().parents[1] / "results/radius48"
VIEWS = ("overall", "summary", "cells", "cost", "savings", "decomposition", "changes", "windows", "diagnosis")
SMALL = 2.35


def multiplier(total, n, b, gap):
    """Gap is a scalar or array from 0 to 1. Only current observations enter it."""
    fraction = (b - 3) / (total - 3)
    floor = 1.96 + 0.5 * (1 - fraction) ** 2
    return floor + sqrt(fraction) * gap * (prior.multiplier(n, b) - floor)


def gap_weight(between, pool):
    if pool == 0:
        return 1.0
    return min(1.0, max(0.0, 3 - 4 * between / pool))


def components(sizes, rows):
    """Recover the residual variance components using only validated measurements."""
    N = sum(sizes)
    b = len(rows)
    residual = []
    between = 0.0
    for g, m in enumerate(sizes):
        M = m - sum(r["group"] == g for r in rows[:3])
        values = [fmean(row["pairs_pct"]) for row in rows[3:] if row["group"] == g]
        if len(values) > 1:
            between += (M / N) ** 2 * (1 / len(values) - 1 / M) * variance(values)
        residual.extend(values)
    pool = variance(residual) * ((N - 3) / N) ** 2 * (1 / (b - 3) - 1 / (N - 3))
    return between, pool


def estimate(sizes, target, seed, rows):
    sizes = prior.frame(sizes)
    result = prior.estimate(sizes, target, seed, rows)
    N = sum(sizes)
    b = result["boards"]
    if N >= 48:
        gap = gap_weight(*components(sizes, rows))
        factor = multiplier(N, PREFIX[target], b, gap)
    else:
        gap = None
        factor = SMALL
    result.update(multiplier=factor, gap_weight=gap, flex_width_pp=result["width_pp"])
    if result["status"] == "estimated":
        h = factor * result["se_pp"]
        point = result["estimate_pct"]
        lo, hi = max(0.0, point - h), min(100.0, point + h)
        result.update(lower_pct=lo, upper_pct=hi, width_pp=hi - lo)
    return result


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
