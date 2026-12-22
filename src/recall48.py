"""Protect the upper margin when the observed tail of the most variable group is thin."""

import argparse
import csv
import json
import sys
from pathlib import Path
from statistics import fmean, stdev, variance

import duet48 as prior
from duet48 import TOL
from flex48 import PREFIX, frame, schedule

OUT = Path(__file__).resolve().parents[1] / "results/recall48"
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
    "history",
    "guards",
)
BONUS = 0.05


def policy(
    before,
    missing,
    center,
    second,
    mid,
    ratio,
    old_lower,
    eligible=True,
    clip=lambda x: max(0.0, min(0.35, x)),
    maximum=max,
):
    """Shared scalar and vector decisions. The cuts do not depend on the alert."""
    room = eligible & (missing >= 2)
    flag = room & (before | (second < 0.40 - TOL) | (center < -0.95 - TOL))
    lower = maximum(old_lower, 0.32 * (eligible & (mid >= 0.10 - TOL) & (ratio < 0.70 - TOL)))
    upper = eligible * clip(5 * (0.075 - mid))
    return room, flag, lower, upper


def tail(sizes, rows):
    scores = [fmean(r["pairs_pct"]) for r in rows]
    groups = [[] for _ in sizes]
    for row, score in zip(rows, scores, strict=True):
        groups[row["group"]].append(score)
    j = max(range(len(groups)), key=lambda i: variance(groups[i]))
    group = groups[j]
    avg, sd = fmean(scores), stdev(scores)
    return sizes[j] - len(group), (fmean(group) - avg) / sd, (sorted(group)[-2] - avg) / sd


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(
        duet48_width_pp=out["width_pp"],
        duet48_alert=out["upper_alert"],
        tail_missing=None,
        tail_center_z=None,
        tail_second_z=None,
    )
    if out["boards"] != 48 or out["raw_alert"] is None:
        return out
    features = tail(sizes, rows)
    enabled, flag, dl, du = policy(
        out["upper_alert"], *features, out["median_z"], out["variance_ratio"], out["lower_cut"]
    )
    point = out["estimate_pct"]
    # Recover visible pre-cut margins. The 48-board no-alert upper uses the full
    # radius except at a low median, even if the previous limit was clipped.
    left = out["lower_margin_pp"] / (1 - out["lower_cut"])
    radius = out["multiplier"] * out["se_pp"]
    right = min(100 - point, radius * (0.8 if out["median_z"] < 0.1 - TOL else 1.0))
    low = max(0.0, point - left * (1 - dl))
    high = min(100.0, point + right * (1 - du + BONUS * flag))
    out.update(
        tail_missing=features[0],
        tail_center_z=features[1],
        tail_second_z=features[2],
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
