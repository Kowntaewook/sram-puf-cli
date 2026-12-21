"""Control upper-tail protection and interval compression separately at 48 boards."""

import argparse
import csv
import json
import sys
from pathlib import Path
from statistics import fmean, stdev

import gate48 as prior
from flex48 import PAIRS, PREFIX, frame, schedule

OUT = Path(__file__).resolve().parents[1] / "results/duet48"
VIEWS = (
    "overall",
    "cells",
    "cost",
    "savings",
    "summary",
    "changes",
    "events",
    "signals",
    "detector",
    "cohorts",
    "neighbours",
    "losses",
    "widths",
)
INDEX = tuple(tuple(j for j, p in enumerate(PAIRS) if r in p) for r in range(9))
TOL = 1e-12


def policy(raw, share, peak, agreement, mid, eligible=True, clip=lambda x: max(0.0, min(0.25, x))):
    """The signal only authorizes an upper addition. Neither cut uses this decision."""
    # Treat roundoff at a decision threshold as equality on both paths.
    enabled = eligible & (share >= 0.55 - TOL) & (peak >= 0.20 - TOL)
    lower = 0.20 * (eligible & (mid >= 0.10 - TOL) & (peak >= 0.25 - TOL))
    upper = 0.25 * (eligible & (mid >= 0.10 - TOL) & (peak < 0.15 - TOL) & (agreement < 0.75))
    upper += eligible * clip(5 * (0.075 - mid))
    return enabled, raw & enabled, lower, upper


def diagnostics(rows, n):
    scores = [fmean(r["pairs_pct"]) for r in rows]
    overall = fmean(scores)
    groups = {}
    for row, x in zip(rows, scores, strict=True):
        groups.setdefault(row["group"], []).append(x)
    share = sum(len(g) * (fmean(g) - overall) ** 2 for g in groups.values()) / sum(
        (x - overall) ** 2 for x in scores
    )
    offsets = [
        [fmean(r["pairs_pct"][j] for j in ids) - score for ids in INDEX]
        for r, score in zip(rows[:n], scores[:n], strict=True)
    ]
    by_record = list(zip(*offsets, strict=True))
    means = list(map(fmean, by_record))
    peak = max(means)
    agreement = max(
        sum(x > TOL for x in group) / n for group, y in zip(by_record, means, strict=True) if peak - y <= TOL
    )
    return share, peak / stdev(scores[3:]), agreement


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(gate48_width_pp=out["width_pp"], group_share=None, record_peak=None, agreement=None)
    if out["boards"] != 48 or out["raw_alert"] is None:
        return out
    n = PREFIX[target]
    share, peak, agreement = diagnostics(rows, n)
    enabled, flag, dl, du = policy(out["raw_alert"], share, peak, agreement, out["median_z"])
    point = out["estimate_pct"]
    # gate48 clips both limits before applying its proportional cuts at 48.
    left = out["lower_margin_pp"] / (1 - out["lower_cut"])
    right = out["upper_margin_pp"] / (1 - out["upper_cut"])
    extra = 0.20 * (1 - 45 / (sum(sizes) - 3)) ** 2 * out["multiplier"] * out["se_pp"]
    low = max(0.0, point - left * (1 - dl))
    high = min(100.0, point + right * (1 - du) + extra * flag)
    out.update(
        group_share=share,
        record_peak=peak,
        agreement=agreement,
        alert_enabled=enabled,
        upper_alert=flag,
        lower_cut=dl,
        upper_cut=du,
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
