"""Calibrate both margins at 48 paid boards from measured records only."""

import argparse
import csv
import json
import sys
from functools import lru_cache
from math import sqrt
from pathlib import Path
from statistics import fmean, stdev
from struct import pack, unpack

import flex48
import recover48
import sides48 as prior
from flex48 import PREFIX, frame, schedule

ROOT = prior.ROOT
OUT = ROOT / "results/within48"
MODEL = ROOT / "validation/within48.json"
VIEWS = prior.VIEWS + ("history", "mechanism")
EXTRA = [
    "matched",
    "max_match",
    "min_match",
    "short_max_sd",
    "short_second_sd",
    "full_max_sd",
    "full_second_sd",
    "noisy_short_z",
    "short_max_z",
    "full_max_z",
    "short_shift",
    "noise_share",
    "scaled_se",
]
FIELDS = prior.prior.FIELDS + ["q"] + EXTRA


@lru_cache(maxsize=1)
def model():
    result = json.loads(MODEL.read_text())
    if result["fields"] != FIELDS:
        raise ValueError("Unexpected feature order")
    return result


def extras(sizes, rows, n, se):
    scores, variances = zip(*(flex48.observe(row) for row in rows), strict=True)
    sd = stdev(scores)
    if sd == 0 or se == 0:
        return [0.0] * len(EXTRA)
    avg = fmean(scores)
    z = [(s - avg) / sd for s in scores]
    noise = [round(sqrt(v), 10) for v in variances]
    full = sorted(noise[:n], reverse=True)
    short = sorted(noise[n:], reverse=True)
    noisy = z[n + noise[n:].index(short[0])] if short[0] else 0.0
    matched = big = small = 0.0
    for row in rows[n:]:
        g = row["group"]
        ids = flex48.INDEX[flex48.TRIPLES.index(tuple(j - 1 for j in row["positions"]))]
        offsets = [
            fmean(r["pairs_pct"][j] for j in ids) - s
            for r, s in zip(rows[:n], scores[:n], strict=True)
            if r["group"] == g
        ]
        if not offsets:
            continue
        effect = fmean(offsets)
        rem = sizes[g] - sum(r["group"] == g for r in rows[:3])
        quota = sum(r["group"] == g for r in rows[3:])
        matched += effect * (rem / quota)
        big = max(big, effect)
        small = min(small, effect)
    values = [
        matched / (sum(sizes) * se),
        big / sd,
        small / sd,
        short[0] / sd,
        short[1] / sd,
        full[0] / sd,
        full[1] / sd,
        noisy,
        max(z[n:]),
        max(z[:n]),
        fmean(z[n:]),
        sqrt(fmean(v * v for v in short)) / sd,
        se / sd,
    ]
    return [round(v, 8) for v in values]


def terms(x, a, b):
    # Include the earlier signed error, risk score, position effects and measured noise.
    return (
        1 + 0 * x[18],
        x[18],
        x[19] * 2,
        2 * (x[20] - 0.8),
        (x[10] - 0.23) * 3,
        (x[26] - 1.35) / 1.25,
        x[27] - 0.62,
        (x[24] - 1),
        (x[25] - 0.32) * 2,
        (x[30] - 2),
        (x[29] - 2),
        (x[2] - 2.8) / 1.5,
        (x[3] - 1.7),
        (x[4] - 0.5),
        (x[7] - 0.14) * 6,
        (x[9] - 0.65) * 4,
        (x[13] - 0.65) * 6,
        (x[15] - 0.44) * 9,
        (x[17] - 28) / 8,
        x[21] * 2,
        (a - 0.55) * 2,
        (b - 0.8) * 2,
        x[31] * 5,
        (x[33] - 0.05) * 28,
    )


def coefficients(x, a, b, guard, minimum=min, maximum=max, choose=lambda mask, v, w: v if mask else w):
    def clip(t, l, h):
        return minimum(h, maximum(l, t))

    feat = [clip(v, -2.0, 2.0) for v in terms(x, a, b)]
    dl, pl, dh, ph = [sum(k * v for k, v in zip(w, feat, strict=True)) for w in model()["weights"]]
    # The final intercept changes and upper reduction were fixed on stream 11.
    lower = choose(guard, 0.65 * a + clip(pl, -0.27, 0.50) - 0.015, a * (clip(1.15 + dl, 0.86, 1.75) - 0.028))
    quiet = clip(3.4 - 3 * maximum(x[10] - 0.10, 0.0) + ph, 1.15, 4.20)
    trim = clip(maximum((1.0 - x[20]) * 4, (x[10] - 0.26) * 8), 0, 0.80)
    exposed = b * (clip(1.15 + dh, 0.86, 1.75) - 0.009) + 0.22 * clip((x[19] - 0.002) / 0.008, 0, 1)
    return maximum(0.08, lower), choose(guard, quiet + 0.03 - trim, exposed)


def estimate(sizes, target, seed, rows):
    sizes = frame(sizes)
    out = prior.estimate(sizes, target, seed, rows)
    out.update(
        sides48_width_pp=out["width_pp"],
        sides48_lower_floor_pp=out["lower_floor_pp"],
        matched_se=None,
        lower_residual_se=None,
        upper_residual_se=None,
    )
    if not out["adjusted_margins"]:
        return out
    m = out["estimate_pct"]
    se = out["interval_se_pp"]
    r = out["offset_se"]
    x = (
        recover48.features(sizes, rows, target, m)
        + [r, out["risk_score"], out["upper_quantile_se"]]
        + extras(sizes, rows, PREFIX[target], se)
    )
    # Match the single-precision tree inputs used in training.
    fmt = "<" + str(len(x)) + "f"
    features = unpack(fmt, pack(fmt, *x))
    a, b = (recover48.tree_sum(model()[key], features) for key in ("lower", "upper"))
    low, high = coefficients(x, a, b, out["upper_buffer"])
    lo = max(0.0, m - se * max(0.25, low - r))
    hi = min(100.0, m + se * max(0.25, high + r))
    out.update(
        lower_pct=lo,
        upper_pct=hi,
        lower_margin_pp=m - lo,
        upper_margin_pp=hi - m,
        width_pp=hi - lo,
        lower_floor_pp=0.0,
        matched_se=x[21],
        lower_residual_se=a,
        upper_residual_se=b,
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
