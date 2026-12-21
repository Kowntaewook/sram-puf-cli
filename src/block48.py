"""Survey the fixed RTNV inventory with ordinal subgroups and current scores only."""

import argparse
import csv
import json
import math
import sys
from functools import cache
from pathlib import Path
from random import Random

import quota48 as old

OUT = old.OUT.parent / "block48"
MODES = ("block48", "cut", "no_cy4", "quota48")
VIEWS = ("summary", "cells", "paid", "cost", "precision", "changes", "diagnosis", "plans", "stress")
# File iteration uses lexicographic keys within each 15-chip part.
NUMBER = tuple(sorted(range(1, 16), key=str)) * 23
PARTS = tuple(tuple(i for i, label in enumerate(old.LABELS) if label == g) for g in range(len(old.SIZES)))


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown report.")
    with (OUT / f"{view}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


@cache
def groups(g, rule):
    ids = PARTS[g]
    if rule == "whole":
        return (ids,)
    if len(ids) != 15:
        raise ValueError("Only individual parts have ordinal splits.")
    kind, *limits = rule.split("_")
    cuts = tuple(map(int, limits))
    if kind == "range" and len(cuts) in (1, 2):
        labels = [sum(NUMBER[j] > v for v in cuts) for j in ids]
    elif kind in ("last", "first") and len(cuts) == 1:
        labels = [(1 + NUMBER[j] % 2) * ((NUMBER[j] > cuts[0]) == (kind == "last")) for j in ids]
    else:
        raise ValueError("Invalid partition.")
    result = tuple(
        tuple(j for j, v in zip(ids, labels, strict=True) if v == k)
        for k in range(len(cuts) + 1 if kind == "range" else 3)
    )
    if min(map(len, result)) < 2:
        raise ValueError("Each subgroup must start with at least two chips.")
    return result


@cache
def allocation(mode, n, b):
    if mode not in MODES or (n, b) not in {(r, max(r, k)) for r in old.PREFIX.values() for k in (24, 36, 48)}:
        raise ValueError("Unexpected method or counts.")
    base, cap = old.allocation("quota48", n, b)
    if mode == "quota48":
        return tuple(("whole", (pair,)) for pair in base), cap
    (row,) = [
        r for r in read("plans") if r["method"] == mode and int(r["reserved"]) == n and int(r["paid"]) == b
    ]
    radius = float(row["radius_pp"])
    spec = []
    for g, size in enumerate(old.SIZES):
        rule = row[f"split{g}"]
        counts = tuple(tuple(map(int, pair.split("/"))) for pair in row[f"counts{g}"].split("|"))
        for block, pair in zip(groups(g, rule), counts, strict=True):
            if len(pair) != 2 or min(pair) < 0 or not 1 <= sum(pair) <= len(block):
                raise ValueError("Invalid subgroup size.")
        if sum(map(sum, counts)) > size - 3:
            raise ValueError("Insufficient residual capacity.")
        spec.append((rule, counts))
    if (
        not 0 < radius <= cap
        or sum(a for _, v in spec for a, _ in v) != n - 3
        or sum(c for _, v in spec for _, c in v) != b - n
    ):
        raise ValueError("Inconsistent survey plan.")
    return tuple(spec), radius


def adjust(counts, remaining):
    """Keep paid full/short totals constant after removing all three pilots."""
    slots = [list(pair) for pair in counts]
    for j, m in enumerate(remaining):
        while sum(slots[j]) > m:
            # Move a short observation first, to the group with most unused capacity.
            col = int(slots[j][1] > 0)
            dest = max(range(len(slots)), key=lambda i: remaining[i] - sum(slots[i]))
            if remaining[dest] <= sum(slots[dest]):
                raise ValueError("No free board.")
            slots[j][col] -= 1
            slots[dest][col] += 1
    return tuple(map(tuple, slots))


def design(pilot_ids, pilot, target, mode):
    k = old.decide(pilot, target)
    n = old.PREFIX[target]
    b = max(n, k)
    table, h = allocation(mode, n, b)
    blocks = []
    for g, (rule, counts) in enumerate(table):
        eligible = [tuple(j for j in block if j not in pilot_ids) for block in groups(g, rule)]
        use = adjust(counts, tuple(map(len, eligible)))
        for pool, (a, c) in zip(eligible, use, strict=True):
            if pool:
                if not 1 <= a + c <= len(pool):
                    raise ValueError("Unrepresented subgroup.")
                blocks.append((pool, a, c))
    return k, b, n, h, blocks


def assignments(seed, target, mode, pilot=None):
    rng = Random(seed)
    ids = rng.sample(range(345), 3)
    full = list(range(1, 10))

    def item(j, pos):
        return {"board": j + 1, "stratum": old.STRATA[old.LABELS[j]], "positions": pos}

    start = [item(j, full.copy()) for j in ids]
    if pilot is None:
        return start, None
    p = [old.rate(v, 9) for v in pilot]
    k, b, n, h, blocks = design(ids, p, target, mode)
    long, short = [], []
    weights = {}
    for pool, a, c in blocks:
        picked = rng.sample(pool, a + c)
        weights.update({j + 1: len(pool) / (a + c) for j in picked})
        long.extend(item(j, full.copy()) for j in picked[:a])
        short.extend(item(j, sorted(rng.sample(full, 3))) for j in picked[a:])
    if len(weights) != b - 3 or len(long) != n - 3 or abs(sum(weights.values()) - 342) > 1e-9:
        raise ArithmeticError("Wrong assignment weights.")
    return start + long + short, (k, b, n, h, weights)


def calculate(rows, seed, target, mode):
    if (
        not isinstance(rows, list)
        or len(rows) < 3
        or any(
            not isinstance(r, dict) or set(r) != {"board", "stratum", "positions", "score_pct"} for r in rows
        )
    ):
        raise ValueError("Supply the scheduled rows with score_pct only.")
    pilot = [r["score_pct"] for r in rows[:3]]
    expected, (k, b, n, h, weights) = assignments(seed, target, mode, pilot)
    if len(rows) != b:
        raise ValueError("Wrong paid count.")
    terms = []
    for i, (r, e) in enumerate(zip(rows, expected, strict=True)):
        if (
            type(r["board"]) is not int
            or any(r[key] != v for key, v in e.items())
            or any(type(x) is not int for x in r["positions"])
        ):
            raise ValueError("Changed order, board, stratum or positions.")
        score = old.rate(r["score_pct"], len(e["positions"]))
        terms.append(score if i < 3 else score * weights[r["board"]])
    point = math.fsum(terms) / 345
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


def typed(k, v):
    if k.startswith(("split", "counts")) or k == "part":
        return v
    return old.typed(k, v)


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    cmd = p.add_mutually_exclusive_group()
    cmd.add_argument("--view", choices=VIEWS)
    cmd.add_argument("--schedule", action="store_true")
    cmd.add_argument("--input")
    p.add_argument("--seed", type=int)
    p.add_argument("--repeat", type=int, choices=(0, 1), help="Select a published simulation run.")
    p.epilog = (
        "Live default is quota48. Choose --method block48 only when the original "
        "RTNV chip number mapping is verified. Board 2 is Chip10 of the first part."
    )
    p.add_argument("--pilot", nargs=3, type=float)
    p.add_argument("--target-rmse", type=float, choices=tuple(old.PREFIX), dest="target")
    p.add_argument("--format", choices=("table", "json", "csv"), default="table")
    for key in ("method", "scenario", "group", "phase", "stop", "reference"):
        p.add_argument("--" + key)
    a = p.parse_args()
    if a.schedule or a.input is not None:
        # The ordinal sampler loses coverage when the board mapping is unknown.
        mode = a.method or "quota48"
        if a.repeat is not None:
            p.error("--repeat selects a report only.")
        if mode not in MODES or a.seed is None or a.target is None or a.format == "csv":
            p.error("Use a live method, --seed and --target-rmse. Output is JSON.")
        if any((a.scenario, a.group, a.phase, a.stop, a.reference)) or (a.pilot and not a.schedule):
            p.error("Remove report filters. Use --pilot only with --schedule.")
        try:
            if a.schedule:
                out = assignments(a.seed, a.target, mode, a.pilot)[0]
            else:
                data = json.load(sys.stdin) if a.input == "-" else json.loads(Path(a.input).read_text())
                out = [calculate(data, a.seed, a.target, mode)]
            print(json.dumps(out, indent=2, allow_nan=False))
        except (ValueError, OSError, OverflowError) as exc:
            p.error(str(exc))
        return
    if a.seed is not None or a.pilot is not None:
        p.error("Use a live command with these options.")
    rows = read(a.view or "summary")
    for key in ("method", "scenario", "group", "phase", "stop", "reference", "target", "repeat"):
        v = getattr(a, key)
        if v is not None:
            rows = [r for r in rows if r.get(key) == str(v)]
    if not rows:
        p.error("No matching rows.")
    if a.format == "csv":
        writer = csv.DictWriter(sys.stdout, rows[0])
        writer.writeheader()
        writer.writerows(rows)
        return
    values = [{k: typed(k, v) for k, v in r.items()} for r in rows]
    if a.format == "json":
        print(json.dumps(values, allow_nan=False, indent=2))
        return
    lines = [
        list(rows[0]),
        *[[f"{v:.6g}" if isinstance(v, float) else str(v) for v in r.values()] for r in values],
    ]
    widths = [max(map(len, items)) for items in zip(*lines, strict=True)]
    for line in lines:
        print("  ".join(v.ljust(w) for v, w in zip(line, widths, strict=True)).rstrip())


if __name__ == "__main__":
    main()
