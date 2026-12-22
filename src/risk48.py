"""Adjust both interval margins using observed sparse risk and paid measurements."""

import argparse
import csv
import json
import sys
from functools import lru_cache
from pathlib import Path

import limit48 as prior
import recover48
import within48
from flex48 import PREFIX, frame, schedule

ROOT = prior.ROOT
OUT = ROOT / "results/risk48"
MODEL = ROOT / "validation/risk48.json"
VIEWS = prior.VIEWS + ("conditions",)
SCORE_TERMS = (0, 2, 32, 33, 34, 35, 36)


@lru_cache(maxsize=1)
def weights():
    obj = json.loads(MODEL.read_text())
    if obj["fields"] != within48.FIELDS or any(len(obj[k]) != 4 for k in ("joint", "score")):
        raise ValueError("Unexpected calibration layout")
    return obj


def basis(x, a, b, minimum=min, maximum=max):
    p = x[19]

    def clip(z):
        return minimum(1.0, maximum(0.0, z))

    # Risk ramps below and above the existing protection threshold.
    return (
        *prior.basis(x, a, b),
        clip(p / 0.002),
        clip(p / 0.02),
        clip((p - 0.02) / 0.15),
        clip((p - 0.17) / 0.5),
        clip((p - 0.5) / 0.5),
        clip((x[20] - 0.75) * 4),
        clip((x[10] - 0.18) * 6),
        clip((x[26] - 0.7) * 2),
        clip((x[27] - 0.25) * 2),
    )


def margins(
    x,
    a,
    b,
    low,
    high,
    guard,
    se,
    floor,
    minimum=min,
    maximum=max,
    choose=lambda mask, u, v: u if mask else v,
    score_only=False,
):
    """Use absolute input margins and the unscaled, eligible floor in percentage points."""
    feat = [minimum(2.0, maximum(-2.0, v)) for v in basis(x, a, b, minimum, maximum)]
    if score_only:
        feat = [feat[i] for i in SCORE_TERMS]

    def project(w, offset):
        return minimum(0.36, maximum(-0.27, offset + sum(k * v for k, v in zip(w, feat, strict=True))))

    bank = weights()["score" if score_only else "joint"]
    dl, pl, dh, ph = map(project, bank, (0.011, -0.030, -0.006, -0.072))
    left = choose(guard, 0.32 * pl, maximum(0.1, a) * dl)
    right = choose(guard, 1.10 * ph, maximum(0.1, b) * dh)
    return maximum(0.57 * floor, maximum(0.08 * se, low + se * left)), maximum(0.06 * se, high + se * right)


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(limit48_width_pp=out["width_pp"], lower_change_pp=0.0, upper_change_pp=0.0)
    if not out["adjusted_margins"]:
        return out
    m, se = out["estimate_pct"], out["interval_se_pp"]
    a, b = out["lower_residual_se"], out["upper_residual_se"]
    x = (
        recover48.features(sizes, rows, target, m)
        + [out["offset_se"], out["risk_score"], out["upper_quantile_se"]]
        + within48.extras(sizes, rows, PREFIX[target], se)
    )
    l0, h0 = out["lower_margin_pp"], out["upper_margin_pp"]
    left, right = margins(x, a, b, l0, h0, out["upper_buffer"], se, out["tailfit48_lower_floor_pp"])
    lo, hi = max(0.0, m - left), min(100.0, m + right)
    out.update(
        lower_pct=lo,
        upper_pct=hi,
        lower_margin_pp=m - lo,
        upper_margin_pp=hi - m,
        width_pp=hi - lo,
        lower_change_pp=(m - lo) - l0,
        upper_change_pp=(hi - m) - h0,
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
