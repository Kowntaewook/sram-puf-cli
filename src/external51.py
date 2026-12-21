"""Inspect the locked external eligibility audit and separate replay checks."""

import argparse
import csv
import json
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "results/external51"
VIEWS = ("summary", "eligibility", "audit", "cells", "cost", "savings", "changes", "diagnostic", "overall")
FILTERS = ("phase", "source", "group", "method", "scenario", "status", "stop", "target", "repeat")


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown view")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def typed(v):
    if v == "":
        return None
    try:
        return int(v)
    except ValueError:
        try:
            return float(v)
        except ValueError:
            return v


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="mix is a sensitivity study with 51 entries. See --view eligibility for primary exclusions.",
    )
    parser.add_argument("--view", choices=VIEWS, default="summary")
    parser.add_argument("--format", choices=("table", "csv", "json"), default="table")
    for key in FILTERS:
        parser.add_argument("--" + key)
    opts = parser.parse_args()
    filters = {k: getattr(opts, k) for k in FILTERS if getattr(opts, k) is not None}
    rows = [r for r in read(opts.view) if all(r.get(k) == v for k, v in filters.items())]
    if not rows:
        parser.error("No matching rows.")
    if opts.format == "csv":
        writer = csv.DictWriter(sys.stdout, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
        return
    values = [{k: typed(v) for k, v in r.items()} for r in rows]
    if opts.format == "json":
        print(json.dumps(values, indent=2, allow_nan=False))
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


if __name__ == "__main__":
    main()
