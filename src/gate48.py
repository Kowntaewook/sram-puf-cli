"""Choose the upper-tail alert by measured count, without changing the survey."""

import argparse
import csv
import json
import sys
from pathlib import Path
from statistics import fmean, median, stdev

import blend48 as prior
import upper48
from flex48 import PREFIX, frame, schedule

OUT = Path(__file__).resolve().parents[1] / "results/gate48"
VIEWS = (
    "overall",
    "cells",
    "savings",
    "cost",
    "changes",
    "widths",
    "events",
    "detector",
    "signals",
    "summary",
    "support",
)
ENABLED = (24, 30, 36)


def adjustments(b, mid, raw, eligible=True):
    """Return an applied flag and proportional cuts on visible margins. Scalars or arrays."""
    quiet = eligible & (raw ^ True)
    high = quiet & (mid >= 0.1)
    low = quiet & (mid < 0.1)
    return raw & (b in ENABLED), 0.05 * high, 0.1875 * low + 0.10 * (high & (b <= 30))


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(
        blend_width_pp=out["width_pp"],
        upper48_width_pp=out["width_pp"],
        raw_alert=None,
        alert_enabled=False,
        upper_alert=None,
        lower_cut=0.0,
        upper_cut=0.0,
        lower_margin_pp=None,
        upper_margin_pp=None,
    )
    if out["status"] != "estimated":
        return out
    point = out["estimate_pct"]
    h = out["multiplier"] * out["se_pp"]
    n, b = PREFIX[target], out["boards"]
    total = sum(sizes)
    low, high = out["lower_pct"], out["upper_pct"]
    if total >= 48 and len(sizes) >= 3 and b < total:
        profile = prior.profile(rows, len(sizes))
        between, pool = prior.old.components(sizes, rows)
        if profile is not None and pool > 0:
            scores = sorted(fmean(row["pairs_pct"]) for row in rows)
            center, sd = fmean(scores), stdev(scores)
            maximum, second, mid = ((q - center) / sd for q in (scores[-1], scores[-2], median(scores)))
            raw, left, right, extra = upper48.factors(
                total, n, b, between / pool, profile[0], maximum, second, mid
            )
            unguarded = h * (1 - out["cut"]) / (1 - out["cut"] + out["guard"])

            def limits(flag):
                return max(0.0, point - unguarded * (left - 0.15 * flag)), min(
                    100.0, point + h * (right + extra * flag)
                )

            old_low, old_high = limits(raw)
            flag, dl, du = adjustments(b, mid, raw)
            low, high = limits(flag)
            low += dl * (point - low)
            high -= du * (high - point)
            out.update(
                upper48_width_pp=old_high - old_low,
                raw_alert=raw,
                alert_enabled=b in ENABLED,
                upper_alert=flag,
                lower_cut=dl,
                upper_cut=du,
                second_z=second,
                median_z=mid,
                variance_ratio=between / pool,
            )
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
    keys = ("panel", "source", "group", "repeat", "scenario", "phase", "method", "stop", "boards")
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
