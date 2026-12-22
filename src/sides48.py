"""Reallocate interval margins at 48 boards while retaining the original survey and alarms."""

import argparse
import csv
import json
import sys
from pathlib import Path

import tailfit48 as prior
from flex48 import PREFIX, frame, schedule

ROOT = prior.ROOT
OUT = ROOT / "results/sides48"
VIEWS = prior.VIEWS + ("balance", "protection")

# Rounded stream 10 calibration. See sides48_fit.py and the locked protocol.
LOW = (0.10, 0.01, -0.02, 0.12, 0.0, -0.03, 0.01, -0.07, 0.03, 0.03, 0.0, -0.03)
HIGH = (-0.06, 0.0, -0.05, -0.02, 0.06, -0.11, -0.04, -0.08, 0.04, 0.17, -0.02, 0.02)


def basis(x, r, q, minimum=min, maximum=max):
    """Scalar or vector features, all directly observed or from frozen predictions."""
    raw = (
        1.0,
        r,
        minimum(1.0, maximum(-0.5, q - 0.7)),
        x["peak"] - 0.3,
        10 * (x["spread"] - 0.45),
        10 * (x["relative"] - 0.65),
        5 * (x["mid"] - 0.12),
        4 * (x["ratio"] - 0.65),
        (x["top"] - 3) / 2,
        x["second"] - 2,
        (x["n"] - 28) / 8,
        x["excess"] - 3,
    )
    return tuple(minimum(2.0, maximum(-2.0, v)) for v in raw)


def margins(x, r, q, guard, se, floor, minimum=min, maximum=max, choose=lambda c, a, b: a if c else b):
    def clip(v, a, b):
        return minimum(b, maximum(a, v))

    features = basis(x, r, q, minimum, maximum)

    def shift(weights):
        return sum(w * v for w, v in zip(weights, features, strict=True))

    a = clip(shift(LOW), -0.12, 0.25)
    b = clip(shift(HIGH), -0.35, 0.28)
    # Split any joint increase above 0.10 SE equally between the two sides.
    trim = maximum(0.0, a + b - 0.10) / 2
    weak = x["peak"] < 0.20
    base = minimum(3.4, 1.32 * q + clip(q - 0.8, 0.0, 0.6))
    low = choose(guard, 0.25, choose(weak, 0.75, 0.50) + a - trim)
    high = choose(guard, choose(weak, 3.25, minimum(3.4, 1.2 + 1.3 * q)), minimum(2.7, base + b - trim))
    return maximum(0.75 * floor, se * maximum(0.25, low - r)), se * maximum(0.25, high + r)


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    active = out["upper_quantile_se"] is not None
    out.update(
        tailfit48_width_pp=out["width_pp"],
        tailfit48_lower_floor_pp=out["lower_floor_pp"],
        adjusted_margins=active,
    )
    if not active:
        return out
    point = out["estimate_pct"]
    x = dict(zip(prior.prior.FIELDS, prior.prior.features(sizes, rows, target, point), strict=True))
    left, right = margins(
        x,
        out["offset_se"],
        out["upper_quantile_se"],
        out["upper_buffer"],
        out["interval_se_pp"],
        out["lower_floor_pp"],
    )
    lo, hi = max(0.0, point - left), min(100.0, point + right)
    out.update(
        lower_floor_pp=0.75 * out["tailfit48_lower_floor_pp"],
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
        "band",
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
