"""Run a two-stage inventory survey with no archive input or fitted score level."""

import argparse
import csv
import json
import math
import sys
from functools import cache
from pathlib import Path
from random import Random
from statistics import fmean, stdev

OUT = Path(__file__).resolve().parents[1] / "results" / "quota48"
PREFIX = {0.2: 36, 0.3: 30, 0.4: 24, 0.5: 24}
SIZES = (15,) * 8 + (90,) + (15,) * 5 + (60,)
STRATA = tuple(
    [f"AMI{i}" for i in range(1, 4)]
    + [f"CY{i}" for i in range(1, 6)]
    + ["IDT"]
    + [f"ISSI{i}" for i in range(1, 6)]
    + ["REA"]
)
LABELS = tuple(i for i, size in enumerate(SIZES) for _ in range(size))
VIEWS = ("summary", "cells", "diagnosis", "cost", "changes", "plans", "precision", "paid")
MODES = ("quota48", "even")


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown table.")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def decide(pilot, target):
    if len(pilot) != 3 or target not in PREFIX:
        raise ValueError("Expected three pilot scores and a supported target.")
    s = stdev(pilot)
    return next((k for k in (24, 36) if s <= target * math.sqrt(k)), 48)


@cache
def allocation(mode, n, b):
    if mode == "quota48":
        (row,) = [r for r in read("plans") if int(r["reserved"]) == n and int(r["paid"]) == b]
        plan = tuple((int(row[f"full{i}"]), int(row[f"short{i}"])) for i in range(len(SIZES)))
        h = float(row["radius_pp"])
    elif mode == "even":
        # Cycle through the inventory in the registered order. No plan file.
        slots = [j % len(SIZES) for j in range(b - 3)]
        plan = tuple((slots[: n - 3].count(j), slots[n - 3 :].count(j)) for j in range(len(SIZES)))
        h = 4.5 / math.sqrt(b - 3)
    else:
        raise ValueError("Unknown design.")
    if (
        not 0 < h < 100
        or not n <= b <= 48
        or sum(v[0] for v in plan) != n - 3
        or sum(v[1] for v in plan) != b - n
        or any(min(v) < 0 or not 1 <= sum(v) <= size - 3 for size, v in zip(SIZES, plan, strict=True))
    ):
        raise ValueError("Invalid inventory plan.")
    return plan, h


def rate(x, reads):
    if type(x) not in (float, int) or not 0 <= x <= 100 * (20 / 36 if reads == 9 else 2 / 3) + 1e-12:
        raise ValueError("Supply a valid mean pair mismatch percentage.")
    return x


def schedule(seed, target, mode, pilot=None):
    rng = Random(seed)
    ids = rng.sample(range(len(LABELS)), 3)

    def item(j, positions):
        return {"board": j + 1, "stratum": STRATA[LABELS[j]], "positions": positions}

    full = list(range(1, 10))
    start = [item(j, full) for j in ids]
    if pilot is None:
        return start
    k = decide([rate(v, 9) for v in pilot], target)
    n = PREFIX[target]
    plan, _ = allocation(mode, n, max(k, n))
    long, short = [], []
    for group, (a, c) in enumerate(plan):
        eligible = [j for j, v in enumerate(LABELS) if v == group and j not in ids]
        picked = rng.sample(eligible, a + c)
        long.extend(item(j, full) for j in picked[:a])
        short.extend(item(j, sorted(rng.sample(full, 3))) for j in picked[a:])
    return start + long + short


def estimate(pilot_ids, pilot, groups, target, mode):
    k = decide(pilot, target)
    n = PREFIX[target]
    b = max(k, n)
    plan, h = allocation(mode, n, b)
    selected = [LABELS[j] for j in pilot_ids]
    if len(set(pilot_ids)) != 3 or len(groups) != len(SIZES):
        raise ValueError("Wrong pilot or stratum count.")
    total = math.fsum(pilot)
    for j, (m, vals, counts) in enumerate(zip(SIZES, groups, plan, strict=True)):
        if len(vals) != sum(counts):
            raise ValueError("Wrong sample size for stratum.")
        total += (m - selected.count(j)) * fmean(vals)
    point = total / sum(SIZES)
    lo, hi = max(0.0, point - h), min(100.0, point + h)
    return {
        "method": mode,
        "stop": k,
        "union_boards": b,
        "records": 9 * n + 3 * (b - n),
        "reference_records": 0,
        "verification_pct": point,
        "lower_pct": lo,
        "upper_pct": hi,
        "width_pp": hi - lo,
    }


def calculate(data, seed, target, mode):
    if not isinstance(data, list) or len(data) < 3:
        raise ValueError("Supply scheduled rows in order with score_pct.")
    if any(not isinstance(r, dict) or set(r) != {"board", "positions", "stratum", "score_pct"} for r in data):
        raise ValueError("Unexpected fields in a scheduled row.")
    pilot = [rate(r["score_pct"], 9) for r in data[:3]]
    expected = schedule(seed, target, mode, pilot)
    if len(data) != len(expected):
        raise ValueError("Missing or unpaid measurements.")
    groups = [[] for _ in STRATA]
    for i, (r, e) in enumerate(zip(data, expected, strict=True)):
        if (
            type(r["board"]) is not int
            or any(r[k] != v for k, v in e.items())
            or any(type(x) is not int for x in r["positions"])
        ):
            raise ValueError("Use the assigned boards, strata and record positions.")
        if i >= 3:
            groups[LABELS[e["board"] - 1]].append(rate(r["score_pct"], len(e["positions"])))
    return estimate([r["board"] - 1 for r in expected[:3]], pilot, groups, target, mode)


def typed(key, v):
    if key in ("method", "scenario", "phase", "kind", "group", "reference", "design", "scheme") or v == "all":
        return v
    return int(v) if v.isdigit() else float(v)


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    cmd = p.add_mutually_exclusive_group()
    cmd.add_argument("--view", choices=VIEWS)
    cmd.add_argument("--schedule", action="store_true")
    cmd.add_argument("--input")
    p.add_argument("--seed", type=int)
    p.add_argument("--pilot", type=float, nargs=3)
    p.add_argument("--target-rmse", dest="target", type=float, choices=tuple(PREFIX))
    p.add_argument("--format", choices=("json", "csv", "table"), default="table")
    for key in ("method", "scenario", "group", "phase", "stop", "reference"):
        p.add_argument("--" + key)
    a = p.parse_args()
    if a.schedule or a.input is not None:
        if a.seed is None or a.target is None or (a.method or "quota48") not in MODES:
            p.error("Supply --seed and --target-rmse with quota48 or even.")
        if (
            any((a.stop, a.group, a.phase, a.reference, a.scenario))
            or (a.pilot and not a.schedule)
            or a.format == "csv"
        ):
            p.error("Remove report filters. Use --pilot only with --schedule.")
        try:
            mode = a.method or "quota48"
            if a.schedule:
                rows = schedule(a.seed, a.target, mode, a.pilot)
            else:
                data = json.load(sys.stdin) if a.input == "-" else json.loads(Path(a.input).read_text())
                rows = [calculate(data, a.seed, a.target, mode)]
            print(json.dumps(rows, indent=2, allow_nan=False))
        except (OSError, ValueError, OverflowError) as e:
            p.error(str(e))
        return
    if a.seed is not None or a.pilot:
        p.error("Only live measurements need a seed or a pilot.")
    rows = read(a.view or "summary")
    for k in ("method", "scenario", "group", "phase", "stop", "target", "reference"):
        v = getattr(a, k)
        if v is not None:
            rows = [r for r in rows if r.get(k) == str(v)]
    if not rows:
        p.error("No matching rows.")
    if a.format == "csv":
        w = csv.DictWriter(sys.stdout, rows[0])
        w.writeheader()
        w.writerows(rows)
    elif a.format == "json":
        print(json.dumps([{k: typed(k, v) for k, v in r.items()} for r in rows], indent=2, allow_nan=False))
    else:
        lines = [list(rows[0])]
        for r in rows:
            values = [typed(k, v) for k, v in r.items()]
            lines.append([f"{v:.6g}" if isinstance(v, float) else str(v) for v in values])
        widths = [max(map(len, col)) for col in zip(*lines, strict=True)]
        for line in lines:
            print("  ".join(v.ljust(w) for v, w in zip(line, widths, strict=True)).rstrip())


if __name__ == "__main__":
    main()
