"""Balance conditional tail errors with a partial lower floor at 48 paid boards."""

import argparse
import csv
import json
import sys
from functools import lru_cache
from pathlib import Path

import recover48
import within48 as prior
from flex48 import PREFIX, frame, schedule

ROOT = prior.ROOT
OUT = ROOT / "results/limit48"
MODEL = ROOT / "validation/limit48.json"
VIEWS = prior.VIEWS


@lru_cache(maxsize=1)
def weights():
    obj = json.loads(MODEL.read_text())
    if obj["fields"] != prior.FIELDS or len(obj["weights"]) != 2:
        raise ValueError("Unexpected calibration layout")
    return obj["weights"]


def basis(x, a, b):
    return (
        *prior.terms(x, a, b),
        (x[22] - 0.45) * 3,
        (x[23] + 0.3) * 3,
        x[28] - 1.7,
        (x[6] - 1) * 2,
        x[1] + 0.5,
        x[11] - 0.7,
        x[8] - 1.6,
        (x[32] - 0.3) * 5,
    )


def margins(
    x, a, b, low, high, guard, se, floor, minimum=min, maximum=max, choose=lambda mask, u, v: u if mask else v
):
    """The input floor is the original absolute margin, before sides48's factor."""
    feat = [minimum(2.0, maximum(-2.0, v)) for v in basis(x, a, b)]

    def step(w):
        return minimum(0.25, maximum(-0.16, sum(k * v for k, v in zip(w, feat, strict=True))))

    dl, dh = map(step, weights())
    # Fixed adjustments from development assignments, including the intercept correction.
    lo = low + choose(guard, 0.017, (dl + 0.005) * maximum(0.1, a))
    hi = high + choose(guard, -0.030, dh * maximum(0.1, b))
    return maximum(0.57 * floor, se * maximum(0.15, lo - x[18])), se * maximum(0.10, hi + x[18])


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out["within48_width_pp"] = out["width_pp"]
    if not out["adjusted_margins"]:
        return out
    m = out["estimate_pct"]
    se = out["interval_se_pp"]
    guard = out["upper_buffer"]
    a, b = out["lower_residual_se"], out["upper_residual_se"]
    x = (
        recover48.features(sizes, rows, target, m)
        + [out["offset_se"], out["risk_score"], out["upper_quantile_se"]]
        + prior.extras(sizes, rows, PREFIX[target], se)
    )
    low, high = prior.coefficients(x, a, b, guard)
    floor = out["tailfit48_lower_floor_pp"]
    left, right = margins(x, a, b, low, high, guard, se, floor)
    lo, hi = max(0.0, m - left), min(100.0, m + right)
    out.update(
        lower_pct=lo,
        upper_pct=hi,
        lower_margin_pp=m - lo,
        upper_margin_pp=hi - m,
        width_pp=hi - lo,
        lower_floor_pp=0.57 * floor,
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
        "subset",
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
