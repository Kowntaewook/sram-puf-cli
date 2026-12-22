"""Reallocate both margins at 48 boards using only the paid survey."""

import argparse
import csv
import json
import sys
from functools import lru_cache
from pathlib import Path

import flex48
import lower48 as prior
import recover48
import within48
from flex48 import PREFIX, frame, schedule

ROOT = prior.ROOT
OUT = ROOT / "results/equal48"
MODEL = ROOT / "validation/equal48.json"
VIEWS = prior.VIEWS
MODES = ("equal48", "compact")
STEPS = (0.55, 0.32, 0.65, 1.10)


@lru_cache(maxsize=1)
def weights():
    obj = json.loads(MODEL.read_text())
    if (
        obj["fields"] != list(prior.FIELDS) + within48.FIELDS
        or [len(w) for w in obj["weights"]] != [71] * 4
        or any(len(obj["offsets"][m]) != 4 for m in MODES)
    ):
        raise ValueError("Unexpected calibration layout")
    return obj


def basis(n, p, r, peak, q, matched, L, H, se, z, x, contrasts, maximum=max):
    # All measurements refer to the current assignment, L and H are standardised.
    return (
        *prior.basis(n, p, r, peak, q, matched, L, H, se, contrasts, maximum),
        (z[1] - 0.4) * 4,
        (z[2] + 0.2) * 4,
        z[3] - 1,
        (z[4] - 0.3) * 2,
        z[5] - 1,
        (z[6] - 0.5) * 3,
        z[7] - 1,
        z[8] - 2,
        z[9] - 2,
        z[10] * 5,
        z[11] * 4,
        (z[12] - 0.05) * 25,
        x[1] + 0.4,
        x[2] - 2,
        x[3] - 1.5,
        x[4],
        x[6] - 1,
        x[7] * 6,
        x[8] - 2,
        (x[9] - 0.6) * 3,
        x[11] - 0.7,
        (x[13] - 0.5) * 4,
        (x[15] - 0.45) * 8,
        x[16] * 30,
        maximum(0.0, 0.6 - H) * 3,
        maximum(0.0, H - 1.1) * 1.5,
        r * (n - 28) / 8,
        matched * (n - 28) / 8,
        z[6] * (n - 28) / 8,
        maximum(0.0, 0.6 - z[6]) * 4,
        z[6] * peak * 4,
        contrasts[4] * z[6],
        z[7] * z[3],
        H * peak,
        L * H,
        maximum(0.0, 0.3 - peak) * H * 4,
    )


def projections(n, p, r, peak, q, matched, low, high, se, z, x, contrasts, minimum=min, maximum=max):
    scale = maximum(1e-15, se)
    terms = basis(n, p, r, peak, q, matched, low / scale, high / scale, se, z, x, contrasts, maximum)
    bounded = [minimum(2.0, maximum(-2.0, v)) for v in terms]
    return [sum(k * v for k, v in zip(w, bounded, strict=True)) for w in weights()["weights"]]


def margins(
    mode,
    projs,
    low,
    high,
    se,
    floor,
    guard,
    minimum=min,
    maximum=max,
    choose=lambda flag, a, b: a if flag else b,
):
    """Both modes use the same projections and the original unscaled lower floor."""
    offsets = weights()["offsets"][mode]
    a, b, c, d = [
        step * minimum(0.42, maximum(-0.30, t + o)) for step, t, o in zip(STEPS, projs, offsets, strict=True)
    ]
    return (
        maximum(0.57 * floor, maximum(0.08 * se, low + se * choose(guard, b, a))),
        maximum(0.06 * se, high + se * choose(guard, d, c)),
    )


def estimate(sizes, target, seed, rows, *, mode="equal48"):
    if mode not in MODES:
        raise ValueError("Unknown policy")
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(
        mode=mode,
        lower48_width_pp=out["width_pp"],
        lower48_lower_change_pp=out["lower_change_pp"],
        lower48_upper_change_pp=out["upper_change_pp"],
        lower_change_pp=0.0,
        upper_change_pp=0.0,
    )
    if not out["adjusted_margins"]:
        return out
    n = PREFIX[target]
    se, m = out["interval_se_pp"], out["estimate_pct"]
    scores, noise = zip(*(flex48.observe(row) for row in rows), strict=True)
    contrasts = prior.contrasts(sizes, [r["group"] for r in rows], scores, noise, n, se)
    z = within48.extras(sizes, rows, n, se)
    x = recover48.features(sizes, rows, target, m)
    l, h = out["lower_margin_pp"], out["upper_margin_pp"]
    proj = projections(
        n,
        out["risk_score"],
        out["offset_se"],
        x[10],
        out["upper_quantile_se"],
        out["matched_se"],
        l,
        h,
        se,
        z,
        x,
        [round(v, 8) for v in contrasts],
    )
    left, right = margins(mode, proj, l, h, se, out["tailfit48_lower_floor_pp"], out["upper_buffer"])
    lo = max(0.0, m - left)
    hi = min(100.0, m + right)
    out.update(
        lower_change_pp=out["lower_pct"] - lo,
        upper_change_pp=hi - out["upper_pct"],
        lower_pct=lo,
        upper_pct=hi,
        lower_margin_pp=m - lo,
        upper_margin_pp=hi - m,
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
    parser.add_argument("--mode", choices=MODES, help="Choose the interval policy for --input.")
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
    if options.mode and options.input is None:
        parser.error("Use --mode with --input and --method to filter result tables.")
    try:
        if options.schedule or options.input is not None:
            if options.seed is None or not options.sizes or options.target is None:
                parser.error("Use --sizes, --seed and --target for measurements.")
            if options.schedule:
                output = schedule(options.sizes, options.target, options.seed, options.pilot)
            else:
                raw = sys.stdin.read() if options.input == "-" else Path(options.input).read_text()
                output = estimate(
                    options.sizes,
                    options.target,
                    options.seed,
                    json.loads(raw),
                    mode=options.mode or MODES[0],
                )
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
