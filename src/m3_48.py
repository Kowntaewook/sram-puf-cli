"""Offline comparison of the frozen external methods on the 154 IoT-LAB boards."""

import argparse
import csv
import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "results/m3_48"
VIEWS = (
    "summary",
    "natural",
    "stops",
    "reached",
    "savings",
    "cost",
    "audit",
    "frames",
    "paired",
    "uncertainty",
    "blocks",
    "trace",
)
COLUMNS = {
    "summary": "group method planned complete impossible partial unobserved observed95 lower95 coverage_min low_min abs_bias_pp rmse_pp width_pp coverage_pct",
    "stops": "window target stop method kind status reached trials hits coverage_pct low_pct abs_bias_pp rmse_pp width_pp",
    "natural": "window target method trials bias_pp abs_bias_pp rmse_pp width_pp coverage_pct low_pct",
    "reached": "window target stop method trials hits coverage_pct low_pct abs_bias_pp rmse_pp width_pp",
    "paired": "window target stop trials previous_bias bias_pp previous_rmse rmse_pp supported_gain supported_loss",
}
TEXT = {"window", "sample", "method", "kind", "group", "status", "metric", "stage"}


def convert(key, s):
    if not s:
        return None
    if key in TEXT or s == "all":
        return s
    return int(s) if s.isdigit() else float(s)


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown result table.")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return [{k: convert(k, v) for k, v in row.items()} for row in csv.DictReader(f)]


def render(view, rows):
    def show(v):
        if v is None:
            return "—"
        return f"{v:.7f}".rstrip("0").rstrip(".") if isinstance(v, float) else str(v)

    keys = COLUMNS[view].split() if view in COLUMNS else list(rows[0])
    data = [keys] + [[show(r[k]) for k in keys] for r in rows]
    widths = [max(map(len, col)) for col in zip(*data, strict=True)]
    return "\n".join("  ".join(x.ljust(w) for x, w in zip(row, widths, strict=True)).rstrip() for row in data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--view", choices=VIEWS, default="summary")
    p.add_argument("--sample", choices=("pooled", "fresh", "confirm"))
    p.add_argument("--window", choices=("02_10", "11_19"))
    p.add_argument("--target", choices=("all", "0.2", "0.3", "0.4", "0.5"))
    p.add_argument("--group", choices=("natural", "stops", "24", "36", "48"))
    p.add_argument("--stop", choices=("all", "24", "36", "48"))
    p.add_argument("--method", choices=("balanced", "robust", "guard", "range", "natural", "fixed46"))
    p.add_argument("--format", choices=("table", "json"), default="table")
    a = p.parse_args()
    rows = read(a.view)
    if "sample" in rows[0] and a.sample is None and a.view != "blocks":
        a.sample = "pooled"
    for key in ("sample", "window", "target", "group", "stop", "method"):
        value = getattr(a, key)
        if value is not None:
            if key not in rows[0]:
                p.error(f"{key} does not apply to {a.view}")
            rows = [r for r in rows if str(r[key]) == value]
            if not rows:
                p.error("No matching rows.")
    print(json.dumps(rows, allow_nan=False, indent=2) if a.format == "json" else render(a.view, rows))


if __name__ == "__main__":
    main()
