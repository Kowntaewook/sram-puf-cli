"""Estimate a repeated nine-record mean from a screened historical archive."""

import argparse
import csv
import json
import sys
from pathlib import Path
from statistics import fmean

import boot
import native48 as old
import selective48
from portable48_method import summarize

OUT = old.OUT.parent / "lean48"
SCREEN = tuple(boot.PAIRS.index(pair) for pair in ((0, 4), (0, 8), (4, 8)))
THRESHOLD = 3.0
LIMIT = 0.1
UPDATE = 0.25
MIX = 0.8
VIEWS = (
    "summary",
    "diagnosis",
    "cells",
    "paired",
    "changes",
    "cost",
    "history",
    "controls",
    "width",
    "sensitivity",
    "follow",
)


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown table.")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def history(rows):
    """Board IDs are local integers 1 through 345. A short row is in 15, 19, 59 pair order."""
    if not isinstance(rows, list) or len(rows) != 345:
        raise ValueError("Supply a reference for each of the 345 panel boards.")
    scores = {}
    n = 0
    for r in rows:
        if not isinstance(r, dict) or set(r) != {"board", "pairs_pct"}:
            raise ValueError("Supply board and pairs_pct on each reference row.")
        k, x = r["board"], r["pairs_pct"]
        if type(k) is not int or k not in range(1, 346) or k in scores:
            raise ValueError("Invalid or repeated historical board.")
        if (
            not isinstance(x, list)
            or len(x) not in (3, 36)
            or any(type(v) not in (int, float) or not 0 <= v <= 100 for v in x)
        ):
            raise ValueError("Expected 3 or 36 historical pair percentages.")
        first = x if len(x) == 3 else [x[j] for j in SCREEN]
        short = max(first) < THRESHOLD
        if short != (len(x) == 3) or fmean(x) > 100 * 20 / 36 + 1e-12:
            raise ValueError("Use only three pairs below the screening threshold and all 36 otherwise.")
        n += 3 if short else 9
        scores[k] = fmean(x)
    return scores, n


def tail(x):
    return min(2.0, max(0.0, x - 5.0))


def predict(rows, matched, population):
    n = len(rows)
    votes = [sum(v == j for _, v, _ in rows) for j in range(9)]
    peak = votes.index(max(votes))
    flag = 3 * votes[peak] >= n and votes.count(votes[peak]) == 1
    d = [v[peak] if flag else 0.0 for _, _, v in rows]
    change = UPDATE * fmean(
        min(LIMIT, max(-LIMIT, y - a - h)) for (y, _, _), a, h in zip(rows, d, matched, strict=True)
    )
    power = fmean(map(old.moment, matched)) / max(1e-12, fmean(map(old.moment, population)))
    mass = fmean(map(tail, population))
    high = fmean(map(tail, matched)) / mass if mass > 0 else power
    weight = MIX * min(1.0, power)
    scale = max(0.1, power + weight * (high - power))
    shift = min(1.0, max(0.0, fmean(d) / scale))
    return fmean(population) + change + shift, peak + 1 if flag else 0, change, shift


def calculate(data, total, target, stop, *, reference):
    if (
        total != 345
        or not isinstance(data, dict)
        or set(data) != {"prefix", "continuation_pct"}
        or not isinstance(data["prefix"], list)
    ):
        raise ValueError("Supply the 345-board panel, paid prefix and continuation_pct.")
    scores, reads = reference
    seen = set()
    prefix = []
    matched = []
    for row in data["prefix"]:
        k = row.get("board") if isinstance(row, dict) else None
        if type(k) is not int or k not in scores or k in seen:
            raise ValueError("Supply unique paid board numbers matching the historical panel.")
        seen.add(k)
        matched.append(scores[k])
        prefix.append({k: v for k, v in row.items() if k != "board"})
    current = {"prefix": prefix, "continuation_pct": data["continuation_pct"]}
    out = selective48.calculate(current, total, target, stop)
    if out["choice"] != "balanced":
        raise ValueError("This study covers only the original-scale balanced route.")
    value, index, change, shift = predict(
        [old.profile(r["pairs_pct"]) for r in prefix], matched, list(scores.values())
    )
    width = out["upper_pct"] - out["lower_pct"]
    lo = max(0.0, min(100 - width, value - width / 2))
    hi = lo + width
    point = min(hi, max(lo, value))
    return {
        **{k: out[k] for k in ("stop", "audit_boards", "union_boards", "records")},
        **summarize(point, lo, hi),
        "method": "lean48",
        "record_peak": index,
        "reference_records": reads,
        "paired_change_pp": change,
        "record_shift_pp": shift,
        "scope_note": "Retrospective follow-up only. Match historical board identities and exclude the nine current records.",
    }


def main():
    if any(v.split("=")[0] in ("--input", "--schedule") for v in sys.argv[1:]):
        from functools import partial

        import natural48

        parser = natural48.parser(__doc__, views=VIEWS)
        parser.allow_abbrev = False
        parser.add_argument(
            "--reference-file", type=Path, help="Historical JSON array. Match board IDs to the paid prefix."
        )
        args = parser.parse_args()
        try:
            if args.schedule:
                if args.reference_file or args.total != 345:
                    raise ValueError("Use the 345-board schedule without a reference file.")
                result = natural48.run(args)
            else:
                if args.scope != "external" or not args.reference_file:
                    raise ValueError("Use --scope external and --reference-file for this panel.")
                ref = history(json.loads(args.reference_file.read_text()))
                result = natural48.run(args, calculator=partial(calculate, reference=ref))
            natural48.display.show(result, args.format, None)
        except (ValueError, OSError, OverflowError) as e:
            parser.error(str(e))
        return
    import m3_48

    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--view", choices=VIEWS, default="summary")
    parser.add_argument("--target-rmse", dest="target", type=float)
    for field in ("phase", "method", "scenario", "stop", "group", "reference"):
        parser.add_argument("--" + field)
    parser.add_argument("--format", choices=("json", "csv", "table"), default="table")
    args = parser.parse_args()
    rows = read(args.view)
    for k, v in vars(args).items():
        if v is not None and k not in ("view", "format"):
            rows = [r for r in rows if r.get(k) == str(v)]
    if not rows:
        parser.error("No matching rows.")
    if args.format == "csv":
        w = csv.DictWriter(sys.stdout, rows[0])
        w.writeheader()
        w.writerows(rows)
        return
    labels = {"phase", "method", "scenario", "group", "kind", "reference", "scheme"}
    typed = [{k: v if k in labels else m3_48.convert(k, v) for k, v in row.items()} for row in rows]
    print(
        json.dumps(typed, allow_nan=False, indent=2)
        if args.format == "json"
        else m3_48.render("lean48", typed)
    )


if __name__ == "__main__":
    main()
