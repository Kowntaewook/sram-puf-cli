"""Use observable dispersion across groups to resize finite-frame mean intervals."""

import argparse
import csv
import json
import sys
from math import sqrt
from pathlib import Path
from statistics import fmean, median, pstdev, stdev, variance

import radius48 as old
from flex48 import PREFIX, frame, schedule

OUT = Path(__file__).resolve().parents[1] / "results/blend48"
VIEWS = ("overall", "cells", "cost", "savings", "changes", "misses", "diagnosis", "neighbours")
SMALL = 2.25
SINGLE = 0.99


def clip(x):
    return min(1.0, max(0.0, x))


def weights(total, n, b, ratio, spread, separation, bound=clip):
    """Shared scalar/array rule. All inputs are available on the current draw."""
    f = (b - 3) / (total - 3)
    u = bound(8 * spread - 3) if b == n else 0.0
    v = bound(6 * separation - 1)
    guard = bound(6 * f - 3) * bound(5 * (0.9 - ratio)) * (1 - v)
    cut = 0.10 * v * bound(2 * ratio) * (n / b) + 0.05 * bound(5 * ratio - 4)
    return u, (1 - u) * cut, (1 - u) * 0.08 * guard * (n / b) ** 4


def profile(rows, groups):
    """Include pilots for the shape diagnostics, never in the residual variance."""
    parts = [[] for _ in range(groups)]
    for row in rows:
        parts[row["group"]].append(fmean(row["pairs_pct"]))
    if min(map(len, parts)) < 2:
        return None
    sd = stdev(x for v in parts for x in v)
    if not sd:
        return None
    var = [variance(q) for q in parts]
    largest = var.index(max(var))
    # Treat roundoff-scale differences as ties, including constant groups.
    tol = 1e-12 * max(sd**2, var[largest])
    if sum(var[largest] - v <= tol for v in var) > 1:
        return None
    others = [fmean(q) for i, q in enumerate(parts) if i != largest]
    return sqrt(median(var)) / sd, pstdev(others) / sd


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    result = old.estimate(sizes, target, seed, rows)
    result.update(radius48_width_pp=result["width_pp"], pool_relief=0.0, cut=0.0, guard=0.0)
    if result["status"] != "estimated":
        return result
    total, b = sum(sizes), result["boards"]
    factor, se = result["multiplier"], result["se_pp"]
    if total < 48:
        factor = SMALL
    elif len(sizes) == 1 and b == PREFIX[target]:
        factor *= SINGLE
        result["cut"] = 1 - SINGLE
    elif len(sizes) >= 3:
        feature = profile(rows, len(sizes))
        between, pool = old.components(sizes, rows)
        if feature is not None and pool > 0:
            n = PREFIX[target]
            u, cut, guard = weights(total, n, b, between / pool, *feature)
            base = old.multiplier(total, n, b, 0)
            factor = (factor - u * (factor - base)) * (1 - cut + guard)
            se = sqrt(max(0.0, se**2 - 0.9 * u * max(0.0, pool - between)))
            result.update(pool_relief=u, cut=cut, guard=guard)
    h = factor * se
    lo = max(0.0, result["estimate_pct"] - h)
    hi = min(100.0, result["estimate_pct"] + h)
    result.update(multiplier=factor, se_pp=se, lower_pct=lo, upper_pct=hi, width_pp=hi - lo)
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
