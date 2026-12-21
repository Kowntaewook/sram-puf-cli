"""Correct selection at 36 boards and compare with drift48."""

import argparse
import csv
import json
import sys
from math import fsum, sqrt
from pathlib import Path
from statistics import fmean

import drift48 as prior

OUT = Path(__file__).resolve().parents[1] / "results/selective48"
VIEWS = (
    "summary",
    "cells",
    "diagnosis",
    "marginal",
    "paired",
    "transfer",
    "history",
    "cost",
    "bills",
    "m3",
    "m3_summary",
)
EPS = prior.EPS
# Precomputed from the historical 0.2/36 routing log, verified during replay.
HISTORY_SE = 0.1388564073450889
SCALE = 2.4


def radius(se):
    return max(prior.FLOOR, SCALE * se)


def influential(z):
    """First-check slots that dominate dispersion and change the precision decision."""
    first = z[:24]
    avg = fmean(first)
    squares = [(a - avg) ** 2 for a in first]
    ss = fsum(squares)
    order = []
    for _ in range(2):
        remaining = [j for j in range(24) if j not in order]
        peak = max(squares[j] for j in remaining)
        order.append(next(j for j in remaining if squares[j] >= peak - EPS))
    for count in (1, 2):
        slots = order[:count]
        if count == 1 and squares[slots[0]] < ss / 2 - EPS:
            continue
        rest = [v for j, v in enumerate(first) if j not in slots]
        center = fmean(rest)
        se = sqrt(fsum((v - center) ** 2 for v in rest) / (len(rest) * (len(rest) - 1)))
        if se <= 0.2 + EPS:
            return slots
    return []


def corrected(y, slots, total, full_se, balanced):
    """Return point, interval center, radius and the weight on balanced."""
    count = len(slots)
    rest = [v for i, v in enumerate(y) if i not in slots]
    mean = fmean(rest)
    remaining = total - count
    n = len(rest)
    sd = sqrt(fsum((v - mean) ** 2 for v in rest) / (n - 1))
    center = fsum(y[j] for j in slots) / total + (remaining / total) * mean
    se = (remaining / total) * sd * sqrt(1 / n - 1 / remaining)
    half = radius(se)
    gap = abs(balanced - center)
    weight = 0.5 * min(1.0, max(0.0, 3 - gap / full_se)) if full_se > EPS else 0.0
    if weight * gap > half:
        weight = 0.0
    return center + weight * (balanced - center), center, half, weight


def calculate(data, total, target, stop):
    """Use only paid scores, the supplied schedule and the known frame size."""
    import boot
    from range48_external import balanced

    old = prior.calculate(data, total, target, stop)
    n = old["audit_boards"]
    mean_route = old["choice"] == "mean"
    full_se = old["reserved_se_pp"] * sqrt(1 - n / total)
    slots = []
    eligible = (
        (target, stop) == (0.2, 36)
        and not old.get("singleton_guard", False)
        and (mean_route or old["reserved_se_pp"] < HISTORY_SE - EPS)
    )
    if eligible:
        z = []
        for row in data["prefix"][:24]:
            col = boot.INDEX[tuple(sorted(j - 1 for j in row["triple"]))]
            z.append(sum(row["pairs_pct"][j] for j in boot.TRIPLE_PAIRS[col]) / 3)
        slots = influential(z)
    point = old["verification_pct"]
    lo, hi = old["lower_pct"], old["upper_pct"]
    choice = old["choice"]
    weight = float(not mean_route)
    if slots:
        y = [fmean(r["pairs_pct"]) for r in data["prefix"]]
        anchor = balanced(data, total, target, stop)["verification_pct"] if mean_route else point
        point, mid, h, weight = corrected(y, slots, total, full_se, anchor)
        choice = "blend" if weight else "reweighted"
        lo, hi = max(0.0, mid - h), min(100.0, mid + h)
    elif eligible or (mean_route and not old["singleton_guard"]):
        point = old["reserved_mean_pct"]
        choice, weight = "mean", 0.0
        h = radius(full_se)
        lo, hi = max(0.0, point - h), min(100.0, point + h)
    result = {
        k: old[k]
        for k in (
            "stop",
            "audit_boards",
            "union_boards",
            "records",
            "reserved_mean_pct",
            "reserved_se_pp",
            "core_block_se_pp",
        )
    }
    result.update(
        method="selective48",
        choice=choice,
        verification_pct=point,
        lower_pct=lo,
        upper_pct=hi,
        width_pp=hi - lo,
        conditional_center_pct=(lo + hi) / 2,
        interval_shift_pp=(lo + hi) / 2 - point,
        selected_slots=[j + 1 for j in slots],
        balanced_weight=weight,
        singleton_guard=old.get("singleton_guard", False),
        drift48_pct=old["verification_pct"],
        requires_manufacturer=False,
        scope_note="Exploratory conditional correction on observed scores.",
    )
    return result


def read(view, first=False):
    if view not in VIEWS:
        raise ValueError("Unknown comparison.")
    folder = OUT / "first" if first else OUT
    if first and view == "marginal":
        raise ValueError("No marginal view for the first method.")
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
    p.add_argument("--view", choices=VIEWS, default="summary")
    p.add_argument("--first", action="store_true", help="Read the frozen initial comparison.")
    p.add_argument("--format", choices=("json", "table", "csv"), default="table")
    p.add_argument("--target-rmse", dest="target", type=float)
    for field in ("phase", "scenario", "stop", "kind", "window", "method", "group", "scope", "transform"):
        p.add_argument("--" + field)
    a = p.parse_args()
    try:
        rows = read(a.view, a.first)
    except ValueError as exc:
        p.error(str(exc))
    if a.view == "summary" and not a.group:
        a.group = "rare"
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
    text = {"phase", "scenario", "kind", "window", "method", "group", "scope", "evidence", "transform"}
    typed = [{k: v if k in text else m3_48.convert(k, v) for k, v in r.items()} for r in rows]
    print(
        json.dumps(typed, allow_nan=False, indent=2)
        if a.format == "json"
        else m3_48.render("selective48", typed)
    )


if __name__ == "__main__":
    main()
