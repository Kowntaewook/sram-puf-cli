"""Choose an external estimate after the original 48-slot measurement plan."""

import csv
from math import sqrt
from pathlib import Path
from statistics import fmean, stdev

import center48
import natural48
from portable48_method import summarize
from range48_design import CHANGES
from range48_external import balanced

OUT = Path(__file__).resolve().parents[1] / "results/drift48"
EPS = 1e-12  # pp, allow for roundoff when averaging 36 pairs
LIMIT, CORE, FLOOR, SCALE = 0.10, 0.05, 0.05, 2.58
VIEWS = ("summary", "cells", "paired", "cost", "stress", "history", "routing", "bounds")


def choose(se, core_se):
    # Scalar and vector implementations compare the same uncorrected SEs.
    return (se <= LIMIT + EPS) | (core_se <= CORE + EPS)


def diagnostics(y):
    mean = fmean(y)
    far = max(range(len(y)), key=lambda j: abs(y[j] - mean))
    return stdev(y) / sqrt(len(y)), stdev(y[:far] + y[far + 1 :]) / sqrt(len(y) - 1)


def calculate(data, total, target, stop):
    """Validate the recorded plan before selecting. No population scores are accepted."""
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
    if choose(se, core):
        h = max(FLOOR, SCALE * se * sqrt(1 - len(y) / total))
        result = {k: audit[k] for k in ("stop", "audit_boards", "union_boards", "records")}
        result.update(
            summarize(mean, max(0.0, mean - h), min(100.0, mean + h)),
            conditional_center_pct=mean,
            interval_shift_pp=0.0,
            requires_manufacturer=False,
            choice="mean",
            reason="low_se" if se <= LIMIT + EPS else "tight_core",
            scope_note="Exploratory reserved mean. Coverage depends on the panel and stop.",
        )
    else:
        result = balanced(data, total, target, stop)
        result.update(choice="balanced", reason="retain_correction")
    result.update(method="drift48", reserved_mean_pct=mean, reserved_se_pp=se, core_se_pp=core)
    return result


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown drift48 view.")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def main():
    p = natural48.parser(__doc__, views=VIEWS, changes=CHANGES, groups="Use natural or 24 for M3 summaries.")
    p.add_argument("--phase", choices=("original", "repeat"))
    p.add_argument("--window", choices=("02_10", "11_19"))
    p.add_argument("--scenario")
    a = p.parse_args()
    try:
        if a.input is not None or a.schedule:
            if a.window or a.scenario:
                raise ValueError("Remove report filters from live commands.")
            rows = natural48.run(a, calculator=calculate)
        else:
            if any(v is not None for v in (a.scope, a.total, a.seed, a.addresses)):
                raise ValueError("Use --input or --schedule for live options.")
            rows = read(a.view or "summary")
            filters = dict(natural48.filters(a), window=a.window, scenario=a.scenario)
            if not a.sample and "sample" in rows[0] and a.view != "routing":
                filters["sample"] = "pooled"
            if not a.group and (a.view or "summary") == "summary":
                filters["group"] = "natural"
            for k, value in filters.items():
                if value is not None:
                    rows = [r for r in rows if r.get(k) == str(value)]
            if not rows:
                raise ValueError("No results for these filters.")
        natural48.display.show(rows, a.format, None)
    except (ValueError, OSError, OverflowError) as err:
        p.error(str(err))


if __name__ == "__main__":
    main()
