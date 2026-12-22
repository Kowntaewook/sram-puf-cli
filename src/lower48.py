"""Adjust the lower margin using paid short and complete observations at 48 boards."""

import argparse
import csv
import json
import sys
from functools import lru_cache
from pathlib import Path

import flex48
import risk48 as prior
from flex48 import PREFIX, frame, schedule
from lower48_features import FIELDS, contrasts

ROOT = prior.ROOT
OUT = ROOT / "results/lower48"
MODEL = ROOT / "validation/lower48.json"
VIEWS = (
    "overall",
    "cells",
    "cost",
    "savings",
    "signals",
    "summary",
    "changes",
    "sparse",
    "detector",
    "conditions",
    "history",
    "mechanism",
    "balance",
    "protection",
    "losses",
)


@lru_cache(maxsize=1)
def weights():
    obj = json.loads(MODEL.read_text())
    if obj["fields"] != list(FIELDS) or any(
        [len(w) for w in obj[k]] != [count] * 2 for k, count in (("joint", 35), ("reduced", 16))
    ):
        raise ValueError("Unexpected calibration layout")
    return obj


def basis(n, p, offset, peak, q, matched, low, high, se, contrasts, maximum=max):
    """Margins low and high are expressed in standard error units."""
    a, b, c, d, e, f, h, u, v, power, unc, asym = contrasts
    return (
        1.0 + 0 * p,
        (n - 28) / 8 + 0 * p,
        p * 2,
        p * 70,
        p * 900,
        (p - 0.02) * 10,
        offset,
        peak * 4,
        (q - 0.8) * 3,
        matched * 2,
        low,
        high,
        high * 0.45,
        (se - 0.12) * 12,
        maximum(0.0, low - 0.85) * 2,
        maximum(0.0, 0.5 - low) * 4,
        a * 0.5,
        b * 2,
        c,
        d,
        e,
        f * 0.5,
        h * 0.5,
        u,
        v,
        power,
        unc,
        asym * 0.5,
        maximum(0.0, d - 0.5),
        maximum(0.0, u - 0.6) * 2,
        maximum(0.0, b),
        d * unc,
        d * matched,
        u * unc,
        v * unc,
    )


def margin(
    n,
    p,
    offset,
    peak,
    q,
    matched,
    low,
    high,
    se,
    floor,
    x,
    guard,
    minimum=min,
    maximum=max,
    choose=lambda flag, a, b: a if flag else b,
    reduced=False,
):
    """Return a lower margin in percentage points. Floor is still unscaled."""
    scale = maximum(se, 1e-15)
    feat = basis(n, p, offset, peak, q, matched, low / scale, high / scale, se, x, maximum)
    if reduced:
        feat = feat[:16]
    bounded = [minimum(2.0, maximum(-2.0, v)) for v in feat]

    def project(w):
        return minimum(0.6, maximum(-0.43, sum(k * z for k, z in zip(w, bounded, strict=True))))

    free, protected = map(project, weights()["reduced" if reduced else "joint"])
    adjustment = choose(guard, 0.36 * protected, 0.60 * free)
    return maximum(0.57 * floor, maximum(0.08 * se, low + adjustment * se))


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(
        risk48_width_pp=out["width_pp"],
        risk48_lower_change_pp=out["lower_change_pp"],
        risk48_upper_change_pp=out["upper_change_pp"],
        lower_change_pp=0.0,
        upper_change_pp=0.0,
    )
    if not out["adjusted_margins"]:
        return out
    n = PREFIX[target]
    scores, noise = zip(*(flex48.observe(row) for row in rows), strict=True)
    se = out["interval_se_pp"]
    values = contrasts(sizes, [r["group"] for r in rows], scores, noise, n, se)
    x = tuple(round(v, 8) for v in values)
    m = out["estimate_pct"]
    peak = prior.recover48.features(sizes, rows, target, m)[10]
    low = margin(
        n,
        out["risk_score"],
        out["offset_se"],
        peak,
        out["upper_quantile_se"],
        out["matched_se"],
        out["lower_margin_pp"],
        out["upper_margin_pp"],
        se,
        out["tailfit48_lower_floor_pp"],
        x,
        out["upper_buffer"],
    )
    left = max(0.0, m - low)
    out.update(
        lower_change_pp=out["lower_pct"] - left,
        lower_pct=left,
        lower_margin_pp=m - left,
        width_pp=out["upper_pct"] - left,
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
