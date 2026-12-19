"""Inspect composition sensitivity or calculate a post-stop residual adjustment."""

import argparse
import json
import sys
from pathlib import Path

import margin48_method as xmc
import pool48_external as external
from center48 import plan, transfer48
from joint48_method import PANELS, PREFIX, models
from pool48_design import CHANGES, COHORTS
from pool48_report import AGGREGATES, SAMPLES, SIZES, read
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
    "repeat",
    "double_stops",
    "pairs",
    "excluded",
    "sensitivity",
    "refits",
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
        "tight": a.tight,
        "outcome": a.outcome,
        "reference": a.reference,
        "cohort": a.cohort,
    }


def report(a):
    view = a.view or "summary"
    shared = {
        "summary",
        *SIZES,
        "training",
        "stops",
        "budget",
        "cost",
        "proposals",
        "history",
        "refits",
        "repeat",
    }
    rows = read(view if view in shared or a.phase == "first" else "guard_" + view)
    match = filters(a)
    if "sample" in rows[0] and not a.sample and view not in ("proposals", "cost", "external_proposals"):
        match["sample"] = "pooled"
    if view == "summary":
        match["family"] = a.family or "complete"
        match["group"] = a.group or "total"
    if view in ("aggregate", "compositions", "fold_summary", "sensitivity") and not a.group:
        match["group"] = "stops"
    selected = [r for r in rows if all(str(r.get(k)) == str(v) for k, v in match.items() if v is not None)]
    if not selected:
        raise ValueError("No rows match these filters.")
    if a.format != "table" or view in ("refits", "budget", "cost", "external_proposals", "proposals"):
        return selected
    columns = (
        "sample",
        "family",
        "cohort",
        "group",
        "tight",
        "outcome",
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
        "vs_margin_wins",
        "vs_margin_losses",
        "vs_select_wins",
        "vs_select_losses",
        "boards",
        "records",
        "peak",
        "abs_bias_delta_pp",
        "rmse_delta_pp",
        "anchor_bias",
        "anchor_rmse",
        "anchor_loss",
        "repeated",
        "fitted_mse_change",
        "mean_abs_point_shift_pp",
        "wins",
        "losses",
        "vs_shrink_wins",
        "vs_shrink_losses",
        "mse_change",
        "vs_taper_wins",
        "vs_taper_losses",
        "vs_partial_losses",
        "variance_change",
        "increment_variance",
        "twice_covariance",
        "square_change",
        "bias_square_change",
        "supported_gain",
        "supported_loss",
    )
    return [{k: row[k] for k in columns if k in row} for row in selected]


def run(a):
    if a.input is None and not a.schedule:
        if any(v is not None for v in (a.scope, a.seed, a.total, a.addresses)):
            raise ValueError("Use --schedule or --input for live options.")
        return report(a)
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
        result = external.calculate(*args, guard=a.phase == "guard")
        result["scope_note"] = (
            "Internal calibration on eight known compositions. The midpoint differs from the point estimate. Extrapolation is possible."
        )
    else:
        if not a.source:
            raise ValueError("Supply the XMC source year chosen in advance.")
        result = xmc.calculate(*args, a.source, a.omit or "none")
        result.update(
            method="pool", choice="margin", scope_note="Unchanged XMC point and interval from margin48."
        )
    return [result]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--view", choices=VIEWS)
    mode.add_argument("--input", help="Recorded assignments in JSON, or - for stdin.")
    mode.add_argument("--schedule", action="store_true", help="Generate a 48-slot measurement schedule.")
    p.add_argument(
        "--phase",
        choices=("first", "guard"),
        default="guard",
        help="External comparison or prediction. XMC results are shared.",
    )
    p.add_argument("--scope", choices=("xmc", "external"))
    p.add_argument("--source", choices=PANELS)
    p.add_argument("--omit", choices=tuple(models()[PANELS[0]]))
    p.add_argument("--family", choices=tuple(SIZES))
    p.add_argument("--sample", choices=SAMPLES)
    p.add_argument("--chip")
    p.add_argument("--method")
    p.add_argument("--cohort", choices=(*COHORTS, *AGGREGATES))
    p.add_argument("--change", choices=("all", *CHANGES))
    p.add_argument(
        "--group",
        help="Examples include focus9, other33, without_one, loss158, other394, ordinary, stops and 36.",
    )
    p.add_argument(
        "--reference",
        choices=(
            "taper",
            "select",
            "shrink",
            "fixed",
            "pool",
            "select_refit",
            "shrink_refit",
            "select_double",
            "shrink_double",
        ),
    )
    p.add_argument("--scheme", choices=("refit", "double"))
    p.add_argument("--outcome", choices=("gain", "loss", "mixed"))
    p.add_argument("--tight", choices=("focus9", "other33", "none"))
    p.add_argument("--target-rmse", type=float, choices=tuple(PREFIX))
    p.add_argument("--stop", choices=("24", "36", "48", "early", "all", "combined"))
    p.add_argument("--total", type=int)
    p.add_argument("--seed", type=int)
    p.add_argument("--addresses", type=int)
    p.add_argument("--format", choices=("table", "csv", "json"), default="table")
    a = p.parse_args()
    try:
        display.show(run(a), a.format, None)
    except (ValueError, OSError, OverflowError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
