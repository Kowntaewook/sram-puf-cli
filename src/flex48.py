"""Estimate the mean of a finite frame from the current survey alone."""

import argparse
import csv
import json
import sys
from itertools import combinations
from math import isfinite, sqrt
from pathlib import Path
from random import Random
from statistics import fmean, pvariance, stdev, variance

OUT = Path(__file__).resolve().parents[1] / "results/flex48"
PREFIX = {0.2: 36, 0.3: 30, 0.4: 24, 0.5: 24}
PAIRS = tuple(combinations(range(9), 2))
TRIPLES = tuple(combinations(range(9), 3))
INDEX = tuple(tuple(PAIRS.index(pair) for pair in combinations(t, 2)) for t in TRIPLES)
SMALL = 3.0


def multiplier(n, b):
    return 2.65 + 1.25 * (b - n) / (b - 3)


def frame(sizes):
    if not isinstance(sizes, (tuple, list)) or any(type(x) != int or x < 1 for x in sizes) or sum(sizes) < 2:
        raise ValueError("Use positive integer group sizes and at least two units.")
    # Reserve at least two observations for every non-singleton group, even at 24.
    return tuple(sizes) if len(sizes) <= 10 else (sum(sizes),)


def decide(pilot, target):
    if len(pilot) != 3 or target not in PREFIX:
        raise ValueError("Three complete pilot scores and a supported target are required.")
    s = stdev(pilot)
    return next((k for k in (24, 36) if s <= target * sqrt(k)), 48)


def allocation(left, paid):
    """Largest proportional deficit, with a variance sample wherever needed."""
    q = [min(m, 2) for m in left]
    b = paid - 3
    if min(left) < 0 or not sum(q) <= b <= sum(left):
        raise ValueError("Infeasible group sizes or reservation.")
    for _ in range(b - sum(q)):
        j = max((i for i, m in enumerate(left) if q[i] < m), key=lambda i: b * left[i] - sum(left) * q[i])
        q[j] += 1
    return tuple(q)


def positions(t):
    return [i + 1 for i in t]


def schedule(sizes, target, seed, pilot=None):
    sizes = frame(sizes)
    total = sum(sizes)
    if target not in PREFIX or type(seed) != int:
        raise ValueError("Expected a target and an integer seed.")
    rng = Random(seed)
    if total < 48:
        return [
            {"board": i + 1, "group": 0, "pairs": [positions(rng.choice(PAIRS)) for _ in range(6)]}
            for i in range(total)
        ]
    first = rng.sample(range(total), 3)

    def group(i):
        j = 0
        while i >= sizes[j]:
            i -= sizes[j]
            j += 1
        return j

    def request(i, full):
        return {
            "board": i + 1,
            "group": group(i),
            "positions": positions(range(9) if full else rng.choice(TRIPLES)),
        }

    out = [request(i, True) for i in first]
    if pilot is None:
        return out
    if len(pilot) != 3 or any(type(x) not in (int, float) or not 0 <= x <= 100 for x in pilot):
        raise ValueError("Three valid pilot percentages are required.")
    n = PREFIX[target]
    b = max(n, decide(pilot, target))
    offset = 0
    candidates = []
    for m in sizes:
        candidates.append([i for i in range(offset, offset + m) if i not in first])
        offset += m
    q = allocation(list(map(len, candidates)), b)
    chosen = [i for group_ids, k in zip(candidates, q, strict=True) for i in rng.sample(group_ids, k)]
    rng.shuffle(chosen)
    return out + [request(i, j < n - 3) for j, i in enumerate(chosen)]


def measurement(values, length):
    if (
        not isinstance(values, list)
        or len(values) != length
        or any(type(x) not in (int, float) or not 0 <= x <= 100 or not isfinite(x) for x in values)
    ):
        raise ValueError("Provide one percentage per requested pair, in request order.")
    return fmean(values)


def observe(row):
    p = row["pairs_pct"]
    if len(row["positions"]) == 9:
        return measurement(p, 36), pvariance([fmean(p[j] for j in idx) for idx in INDEX])
    return measurement(p, 3), 8 * variance(p) / 9


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    N = sum(sizes)
    if not isinstance(rows, list) or not all(isinstance(row, dict) and "pairs_pct" in row for row in rows):
        raise ValueError("Supply the measured schedule as a JSON list.")
    pilot = [measurement(r["pairs_pct"], 36) for r in rows[:3]] if N >= 48 else None
    expected = schedule(sizes, target, seed, pilot)
    if len(rows) != len(expected) or any(
        json.dumps({k: r.get(k) for k in req}, sort_keys=True) != json.dumps(req, sort_keys=True)
        for r, req in zip(rows, expected, strict=True)
    ):
        raise ValueError("The measured rows must match the generated schedule.")
    b = len(rows)
    if N < 48:
        point = fmean(measurement(r["pairs_pct"], 6) for r in rows)
        v = sum(variance(r["pairs_pct"]) for r in rows) / (6 * N * N)
        records = sum(len({i for pair in r["pairs"] for i in pair}) for r in rows)
        stop = N
    else:
        stop = decide(pilot, target)
        records = 9 * PREFIX[target] + 3 * (b - PREFIX[target])
        point = sum(pilot)
        between = within = 0.0
        values = []
        for g, m in enumerate(sizes):
            M = m - sum(r["group"] == g for r in rows[:3])
            if M == 0:
                continue
            part = [r for r in rows[3:] if r["group"] == g]
            q = len(part)
            scores, noise = zip(*(observe(r) for r in part))
            values.extend(scores)
            c = sum(len(r["positions"]) == 3 for r in part)
            point += M * fmean(scores)
            var = variance(scores) if q > 1 else 0.0
            between += (M / N) ** 2 * (1 / q - 1 / M) * var
            within += M * c * fmean(noise) / (q * N * N)
        point /= N
        pool = variance(values) * ((N - 3) / N) ** 2 * (1 / (b - 3) - 1 / (N - 3))
        v = max(between, pool) + within
    radius = (SMALL if N < 48 else multiplier(PREFIX[target], b)) * sqrt(v)
    lo, hi = max(0.0, point - radius), min(100.0, point + radius)
    status = "estimated"
    if not v:
        status = "unresolved"
        lo, hi = None, None
    return {
        "stop": stop,
        "boards": b,
        "records": records,
        "estimate_pct": point,
        "se_pp": sqrt(v),
        "lower_pct": lo,
        "upper_pct": hi,
        "width_pp": hi - lo if v else None,
        "status": status,
    }


VIEWS = ("overall", "summary", "cells", "cost", "savings", "diagnosis", "audit", "attribution")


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
    keys = ("source", "group", "repeat", "scenario", "phase", "method", "stop")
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
