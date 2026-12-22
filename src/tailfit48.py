"""Refine the 48-board interval while preserving sampling, estimates and alerts."""

import argparse
import csv
import json
import sys
from functools import lru_cache
from pathlib import Path

import recover48 as prior
from flex48 import PREFIX, frame, schedule

ROOT = prior.ROOT
OUT = ROOT / "results/tailfit48"
MODEL = ROOT / "validation/tailfit48.json"
VIEWS = prior.VIEWS + ("splits",)
FIELDS = [*prior.FIELDS, "offset_se", "risk_score"]


@lru_cache(maxsize=1)
def model():
    obj = json.loads(MODEL.read_text())
    if obj["fields"] != FIELDS:
        raise ValueError("Unexpected feature order")
    return obj["upper"]


def margins(
    peak, q, pred, guard, se, floor, minimum=min, maximum=max, choose=lambda flag, a, b: a if flag else b
):
    """Use the old protected margin. Taper only the unprotected upper side."""
    low = choose(peak < 0.20, 0.75, 0.50)
    high = minimum(3.40, 1.32 * q + minimum(0.60, maximum(0.0, q - 0.80)))
    left = maximum(floor, maximum(0.25, low - pred) * se)
    # Use the exact operation order of the frozen rule for protected observations.
    right = maximum(0.25, choose(guard, 1.50 + pred + 1.90, high + pred)) * se
    return left, right


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(recover48_width_pp=out["width_pp"], upper_quantile_se=None)
    if out["boards"] != 48 or out["risk_score"] is None:
        return out
    point = out["estimate_pct"]
    x = prior.features(sizes, rows, target, point)
    pred = out["offset_se"]
    q = prior.tree_sum(model(), [*x, pred, out["risk_score"]])
    left, right = margins(
        x[prior.FIELDS.index("peak")],
        q,
        pred,
        out["upper_buffer"],
        out["interval_se_pp"],
        out["lower_floor_pp"],
    )
    lo, hi = max(0.0, point - left), min(100.0, point + right)
    out.update(
        upper_quantile_se=q,
        lower_pct=lo,
        upper_pct=hi,
        lower_margin_pp=point - lo,
        upper_margin_pp=hi - point,
        width_pp=hi - lo,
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
    keys = (
        "panel",
        "source",
        "group",
        "repeat",
        "scenario",
        "phase",
        "method",
        "stop",
        "boards",
        "cohort",
        "split",
    )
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
