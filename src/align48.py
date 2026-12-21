"""Estimate the mean after stopping without changing the selective48 interval."""

import argparse
import csv
import json
import sys
from functools import cache
from math import fsum, isfinite
from statistics import fmean

import selective48 as prior

EPS = prior.EPS
OUT = prior.OUT.parent / "align48"
VIEWS = (
    "summary",
    "cells",
    "natural",
    "transfer",
    "diagnosis",
    "pairs",
    "cost",
    "history",
    "bills",
    "m3",
    "coefficients",
    "holdout",
    "precision",
)
RANKS = (0, 30, 33, 34, 35)
SPREAD = 0.85
COLUMNS = tuple(f"r{j + 1}" for j in RANKS) + ("triple_high", "mismatch")


def direction(y):
    """Require variation in the middle and concentration at one end."""
    a = sorted(y)
    left, right = a[1] - a[0], a[-1] - a[-2]
    if a[-4] - a[3] < SPREAD - EPS or min(left, right) > 0.05 + EPS or abs(left - right) <= EPS:
        return 0
    return 1 if left < right else -1


def features(y, z, sign):
    mu = fmean(y)
    ordered = sorted(y, reverse=sign < 0)
    ranks = tuple(ordered[j] - mu for j in RANKS)
    if len(z) == 24:
        return (*ranks, 0.0, 0.0)
    e = max(abs(t - v) for v, t in zip(y, z, strict=True))
    return (*ranks, (max(z) if sign > 0 else min(z)) - mu, sign * e)


@cache
def weights(stop):
    rows = [r for r in read("coefficients") if r["scheme"] == "both" and int(r["stop"]) == stop]
    if len(rows) != 1:
        raise ValueError("Missing or duplicate coefficients.")
    w = tuple(float(rows[0][k]) for k in COLUMNS)
    if not all(map(isfinite, w)):
        raise ValueError("Invalid coefficients.")
    return w


def calculate(data, total, target, stop):
    import boot

    out = prior.calculate(data, total, target, stop)
    old = out["verification_pct"]
    out.update(method="align48", selective48_pct=old, aligned=False, clipped=False)
    # These are exactly the nonconstant mean and reweighted paths of the previous calculator.
    if target != 0.2 or stop not in (24, 36) or out["singleton_guard"] or out["choice"] == "balanced":
        return out
    rows = data["prefix"]
    y = [fmean(r["pairs_pct"]) for r in rows]
    sign = direction(y)
    if not sign:
        return out
    z = []
    for r in rows[:stop]:
        col = boot.INDEX[tuple(sorted(j - 1 for j in r["triple"]))]
        z.append(fmean(r["pairs_pct"][j] for j in boot.TRIPLE_PAIRS[col]))
    x = features(y, z, sign)
    candidate = fmean(y) + fsum(a * b for a, b in zip(x, weights(stop), strict=True))
    point = min(out["upper_pct"], max(out["lower_pct"], candidate))
    out.update(
        aligned=True,
        clipped=point != candidate,
        verification_pct=point,
        previous_choice=out["choice"],
        choice="aligned",
        previous_balanced_weight=out.pop("balanced_weight"),
        interval_shift_pp=out["conditional_center_pct"] - point,
        scope_note="Exploratory fit on two compressed windows. The previous interval is retained.",
    )
    return out


def read(view, first=False):
    if view not in VIEWS:
        raise ValueError("Unknown comparison.")
    folder = OUT / "first" if first else OUT
    with (folder / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def main():
    if any(v.split("=")[0] in ("--schedule", "--input") for v in sys.argv[1:]):
        import natural48

        natural48.execute(natural48.parser(__doc__, views=VIEWS), calculator=calculate)
        return
    import m3_48

    p = argparse.ArgumentParser(
        description=__doc__,
        allow_abbrev=False,
        epilog="See --schedule --help or --input - --help for live measurements.",
    )
    p.add_argument("--first", action="store_true", help="Show the initial frozen comparison.")
    p.add_argument("--view", choices=VIEWS, default="summary")
    p.add_argument("--format", choices=("json", "table", "csv"), default="table")
    p.add_argument("--target-rmse", dest="target", type=float)
    for field in (
        "phase",
        "scenario",
        "stop",
        "kind",
        "window",
        "method",
        "group",
        "scope",
        "transform",
        "scheme",
    ):
        p.add_argument("--" + field)
    a = p.parse_args()
    try:
        rows = read(a.view, a.first)
    except ValueError as exc:
        p.error(str(exc))
    if a.view == "summary" and not a.group:
        a.group = "stops"
    for k, v in vars(a).items():
        if k not in ("view", "format", "first") and v is not None:
            rows = [r for r in rows if r.get(k) == str(v)]
    if not rows:
        p.error("No matching rows.")
    if a.format == "csv":
        w = csv.DictWriter(sys.stdout, rows[0])
        w.writeheader()
        w.writerows(rows)
        return
    text = {
        "phase",
        "scenario",
        "kind",
        "window",
        "method",
        "group",
        "scope",
        "evidence",
        "transform",
        "scheme",
        "baseline",
        "panel",
    }
    typed = [{k: v if k in text else m3_48.convert(k, v) for k, v in r.items()} for r in rows]
    print(
        json.dumps(typed, allow_nan=False, indent=2) if a.format == "json" else m3_48.render("align48", typed)
    )


if __name__ == "__main__":
    main()
