"""Choose an external estimate after the original 48-slot measurement plan."""

import argparse
import csv
import json
import sys
from math import sqrt
from pathlib import Path
from statistics import fmean, stdev

OUT = Path(__file__).resolve().parents[1] / "results/drift48"
EPS = 1e-12  # pp, allow for roundoff when averaging 36 pairs
LIMIT, CORE, FLOOR, SCALE = 0.10, 0.05, 0.05, 2.58
VIEWS = ("summary", "cells", "paired", "cost", "stress", "history", "routing", "bounds", "follow")


def choose(se, core_se, n, *, initial=False):
    if initial:
        return (se <= LIMIT + EPS) | (core_se <= CORE + EPS)
    # With n <= 36 the block check includes both original cases. Removing
    # the farthest value cannot raise sample SD. Use all n to estimate.
    return core_se * sqrt((n - 1) / 11) <= 0.2 + EPS


def singleton_bounds(mean, total):
    # Among nine binary readings at most 4*5 of 36 pairs can disagree.
    return mean - mean / total, mean + (100 * 20 / 36 - mean) / total


def diagnostics(y):
    mean = fmean(y)
    far = max(range(len(y)), key=lambda j: abs(y[j] - mean))
    return stdev(y) / sqrt(len(y)), stdev(y[:far] + y[far + 1 :]) / sqrt(len(y) - 1)


def calculate(data, total, target, stop, *, initial=False):
    """Validate the recorded plan before selecting. No population scores are accepted."""
    import center48
    from portable48_method import summarize
    from range48_external import balanced

    try:
        audit = center48.calculate(data, total, target, stop)
    except ValueError as err:
        # The old center rejects zero uncertainty after validating individual rows,
        # but before checking the common design, continuation and actual stop.
        if str(err) != "Zero estimated uncertainty." or any(any(r["pairs_pct"]) for r in data["prefix"]):
            raise
        center48.validate_design(data["prefix"])
        if data["continuation_pct"] != [] or stop != 24:
            raise ValueError("An all-zero reservation must stop at 24 without continuation.") from err
        n = len(data["prefix"])
        audit = {"stop": 24, "audit_boards": n, "union_boards": n, "records": 9 * n}
    y = [fmean(row["pairs_pct"]) for row in data["prefix"]]
    se, core = diagnostics(y)
    mean = fmean(y)
    if choose(se, core, len(y), initial=initial):
        h = max(FLOOR, SCALE * se * sqrt(1 - len(y) / total))
        lo, hi = max(0.0, mean - h), min(100.0, mean + h)
        constant = not initial and max(y) - min(y) <= EPS
        if constant:
            a, b = singleton_bounds(mean, total)
            lo, hi = min(lo, a), max(hi, b)
        result = {k: audit[k] for k in ("stop", "audit_boards", "union_boards", "records")}
        result.update(
            summarize(mean, lo, hi),
            singleton_guard=constant,
            conditional_center_pct=(lo + hi) / 2,
            interval_shift_pp=(lo + hi) / 2 - mean,
            requires_manufacturer=False,
            choice="mean",
            reason="low_se" if se <= LIMIT + EPS else "tight_core",
            scope_note="Exploratory reserved mean. Coverage depends on the panel and stop.",
        )
    else:
        result = balanced(data, total, target, stop)
        result.update(choice="balanced", reason="retain_correction")
    result.update(
        method="drift48",
        reserved_mean_pct=mean,
        reserved_se_pp=se,
        core_se_pp=core,
        core_block_se_pp=core * sqrt((len(y) - 1) / 11),
    )
    return result


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown drift48 view.")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def main():
    # Avoid importing the entire calibration stack to read already computed tables.
    if any(v.split("=")[0] in ("--schedule", "--input") for v in sys.argv[1:]):
        import natural48

        natural48.execute(natural48.parser(__doc__, views=VIEWS), calculator=calculate)
        return

    import m3_48

    p = argparse.ArgumentParser(
        description=__doc__,
        allow_abbrev=False,
        epilog="For the live plan or calculator use --schedule --help or --input - --help.",
    )
    p.add_argument("--view", choices=VIEWS, default="summary")
    p.add_argument("--format", choices=("json", "table", "csv"), default="table")
    p.add_argument("--target-rmse", dest="target", type=float)
    for k in ("sample", "group", "phase", "window", "stop", "kind", "change", "scenario", "method", "scope"):
        p.add_argument("--" + k)
    a = p.parse_args()
    rows = read(a.view)
    if not a.sample and "sample" in rows[0] and a.view != "routing":
        a.sample = "pooled"
    if not a.group and a.view == "summary":
        a.group = "natural"
    for k, v in vars(a).items():
        if k not in ("view", "format") and v is not None:
            rows = [r for r in rows if r.get(k) == str(v)]
    if not rows:
        p.error("No results for these filters.")
    if a.format == "csv":
        out = csv.DictWriter(sys.stdout, rows[0])
        out.writeheader()
        out.writerows(rows)
        return
    text = {
        "phase",
        "window",
        "sample",
        "method",
        "group",
        "kind",
        "change",
        "scenario",
        "scope",
        "evidence",
        "panel",
        "impossible",
    }
    typed = [{k: v if k in text else m3_48.convert(k, v) for k, v in r.items()} for r in rows]
    print(
        json.dumps(typed, allow_nan=False, indent=2) if a.format == "json" else m3_48.render("drift48", typed)
    )


if __name__ == "__main__":
    main()
