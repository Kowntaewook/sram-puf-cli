"""Compare mean estimation at natural and fixed stops, or calculate a live estimate."""

import argparse
import json
import sys
from pathlib import Path

import margin48_method as xmc
import natural48_external as external
from center48 import plan, transfer48
from joint48_method import PANELS, PREFIX, models
from natural48_design import CHANGES
from natural48_report import COHORTS, SAMPLES, SIZES, read
from strata48_report import display

VIEWS = (
    "summary",
    *SIZES,
    "training",
    "stops",
    "budget",
    "cost",
    "proposals",
    "history",
    "diagnosis",
    "transitions",
    "attribution",
    "uncertainty",
    "batches",
    "double_stops",
    "pairs",
    "excluded",
    "fold_summary",
    "refit_stops",
    "external",
    "external_proposals",
    "aggregate",
    "compositions",
    "external_stops",
)


def filters(a):
    return {
        "method": a.method,
        "panel": a.chip,
        "change": a.change,
        "group": a.group,
        "sample": a.sample,
        "stop": a.stop,
        "target": a.target_rmse,
        "training": a.source,
        "omitted": a.omit,
        "family": a.family,
        "scheme": a.scheme,
        "outcome": a.outcome,
        "transition": a.transition,
        "reference": a.reference,
        "cohort": a.cohort,
        "phase": getattr(a, "phase", None),
    }


def report(a, *, reader=read, extra_columns=()):
    view = a.view or "aggregate"
    rows = reader(view)
    match = filters(a)
    if (
        "sample" in rows[0]
        and not a.sample
        and view not in ("proposals", "cost", "external_proposals", "batches")
    ):
        match["sample"] = "pooled"
    if view == "summary":
        match["family"] = a.family or "complete"
        match["group"] = a.group or "total"
    if view in ("aggregate", "compositions", "fold_summary") and not a.group:
        match["group"] = "ordinary"
    if view == "aggregate" and not a.cohort:
        match["cohort"] = "established"
    selected = [r for r in rows if all(str(r.get(k)) == str(v) for k, v in match.items() if v is not None)]
    if not selected:
        raise ValueError("No rows match these filters.")
    if a.format != "table" or view in ("batches", "budget", "cost", "external_proposals", "proposals"):
        return selected
    columns = (
        "sample",
        "family",
        "cohort",
        "group",
        "metric",
        "delta_pp",
        "mcse_pp",
        "min_delete_pp",
        "max_delete_pp",
        "outcome",
        "transition",
        "shrink_bias_pp",
        "guard_bias_pp",
        "natural_bias_pp",
        "shrink_rmse_pp",
        "guard_rmse_pp",
        "natural_rmse_pp",
        "scheme",
        "change",
        "panel",
        "target",
        "stop",
        "omitted",
        "training",
        "reference",
        "method",
        "cells",
        "trials",
        "abs_bias_pp",
        "previous_bias",
        "previous_rmse",
        "bias_pp",
        "rmse_pp",
        "width_pp",
        "coverage_pct",
        "coverage_mean",
        "coverage_min",
        "global_low_pct",
        "observed95",
        "vs_guard_wins",
        "vs_guard_losses",
        "vs_guard_same",
        "global95",
        "boards",
        "records",
        "peak",
        "abs_bias_delta_pp",
        "rmse_delta_pp",
        "pool_bias",
        "pool_rmse",
        "repeated",
        "shift_pp",
        "late_weight",
        "late_contribution_pp",
        "early_contribution_pp",
        "vs_shrink_wins",
        "vs_shrink_losses",
        "mse_change",
        "vs_shrink_same",
        "variance_change",
        "increment_variance",
        "twice_covariance",
        "square_change",
        "bias_square_change",
        "supported_gain",
        "supported_loss",
        *extra_columns,
    )
    return [{k: row[k] for k in columns if k in row} for row in selected]


def run(a, *, reader=read, extra_columns=(), calculator=external.calculate):
    if a.input is None and not a.schedule:
        if any(v is not None for v in (a.scope, a.seed, a.total, a.addresses)):
            raise ValueError("Use --schedule or --input for live options.")
        return report(a, reader=reader, extra_columns=extra_columns)
    if any(
        v is not None for k, v in filters(a).items() if k not in ("training", "omitted", "stop", "target")
    ):
        raise ValueError("Remove report filters for a live calculation.")
    if a.target_rmse is None or a.total is None or a.total < 97:
        raise ValueError("Supply a target and a frame of at least 97 chips for the 48-slot schedule.")
    if a.schedule:
        if a.seed is None or a.stop or a.scope or a.source or a.omit:
            raise ValueError("Supply a seed and omit post-measurement options.")
        if a.addresses is not None:
            return transfer48.prefix("nearby", a.total, a.target_rmse, 24, None, a.seed, a.addresses)
        return plan(a.total, a.target_rmse, a.seed)
    if not a.scope or a.seed is not None or a.addresses is not None or a.stop not in ("24", "36", "48"):
        raise ValueError("Specify scope and observed stop without changing the schedule.")
    data = json.load(sys.stdin) if a.input == "-" else json.loads(Path(a.input).read_text())
    args = data, a.total, a.target_rmse, int(a.stop)
    if a.scope == "external":
        if a.source or a.omit:
            raise ValueError("External mode does not use an XMC training year or omission.")
        result = calculator(*args)
        result.setdefault(
            "scope_note",
            "Exploratory rule informed by 25 compositions. The interval uses the calibrated midpoint offset.",
        )
    else:
        if not a.source:
            raise ValueError("Supply the XMC source year chosen in advance.")
        result = xmc.calculate(*args, a.source, a.omit or "none")
        result.update(
            method="pool", choice="margin", scope_note="Unchanged XMC point and interval from margin48."
        )
    return [result]


def parser(
    description,
    *,
    views=VIEWS,
    cohorts=COHORTS,
    changes=CHANGES,
    baseline="shrink",
    groups=None,
    schemes=("refit", "double"),
):
    p = argparse.ArgumentParser(description=description)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--view", choices=views)
    mode.add_argument("--input", help="Recorded assignments in JSON, or - for stdin.")
    mode.add_argument("--schedule", action="store_true", help="Generate a 48-slot measurement schedule.")
    p.add_argument("--scope", choices=("xmc", "external"))
    p.add_argument("--source", choices=PANELS)
    p.add_argument("--omit", choices=tuple(models()[PANELS[0]]))
    p.add_argument("--family", choices=tuple(SIZES))
    p.add_argument("--sample", choices=SAMPLES)
    p.add_argument("--chip")
    p.add_argument("--method")
    p.add_argument("--cohort", choices=tuple(cohorts))
    p.add_argument("--change", choices=("all", *changes))
    p.add_argument(
        "--group",
        help=groups
        or "Examples include ordinary, stops, 48, loss146, other454, late45 and without_one_ordinary.",
    )
    p.add_argument(
        "--reference",
        choices=tuple(m + suffix for suffix in ("", "_refit", "_double") for m in ("guard", baseline)),
    )
    p.add_argument("--transition", choices=("neither", "new", "resolved", "retained"))
    p.add_argument("--scheme", choices=schemes)
    p.add_argument("--outcome", choices=("gain", "loss", "mixed", "same"))
    p.add_argument("--target-rmse", type=float, choices=tuple(PREFIX))
    p.add_argument("--stop", choices=("24", "36", "48", "early", "all", "combined"))
    p.add_argument("--total", type=int)
    p.add_argument("--seed", type=int)
    p.add_argument("--addresses", type=int)
    p.add_argument("--format", choices=("table", "csv", "json"), default="table")
    return p


def execute(p, **options):
    a = p.parse_args()
    try:
        display.show(run(a, **options), a.format, None)
    except (ValueError, OSError, OverflowError) as exc:
        p.error(str(exc))


def main():
    execute(parser(__doc__))


if __name__ == "__main__":
    main()
