"""Historical decomposition and matched comparisons on fresh ordinary and conditional draws."""

from functools import cache
from statistics import fmean

import natural48_report as prior
import robust48_design as initial
import robust48_follow as follow
from natural48_report import (
    SAMPLES,
    SIZES,
    blocks,
    comparisons,
    counts,
    external_cells,
    key,
    load_csv,
)
from robust48_design import (
    COMPARED,
    DOUBLE_NAMES,
    ESTABLISHED,
    EXTRA,
    SEEDS,
)


def read(name, study=follow):
    return prior.read(name) if name in prior.SHARED else load_csv(name, study.OUT)


@cache
def labels():
    bank = external_cells(prior.read("external"))
    ordinary = {k for k in bank if k[0] in ESTABLISHED and k[-1] == "all"}
    losses = {k for k in ordinary if counts([bank[k]], "natural", "guard")[1]}
    if (len(ordinary), len(losses)) != (200, 48):
        raise ValueError("Historical natural groups changed.")
    return {"loss48": losses, "other152": ordinary - losses}


def history():
    raw = prior.read("external")
    data = {s: external_cells(raw, s) for s in SAMPLES}
    for r in prior.read("pairs"):
        cell = key(r)
        if cell[0] not in ESTABLISHED or cell[-1] not in ("all", 24) or r["reference"] != "guard":
            continue
        b = data["pooled"][cell]
        early, late = (b[m]["bias_pp"] for m in ("early", "late"))
        a, g = r["previous_bias"], r["bias_pp"]
        slope = (abs(g) - abs(a)) / (g - a) if g != a else (a > 0) - (a < 0)
        group = "stop24" if cell[-1] == 24 else "loss48" if cell in labels()["loss48"] else "other152"
        yield dict(
            r,
            group=group,
            abs_bias_delta_pp=abs(g) - abs(a),
            rmse_delta_pp=r["rmse_pp"] - r["previous_rmse"],
            variance_change=-r["mse"] - r["square_change"],
            mse_change=-r["mse"],
            early_contribution_pp=(early - a) * slope,
            late_contribution_pp=(late - a) * slope,
            early_loss=counts([b], "early", "guard")[1],
            late_loss=counts([b], "late", "guard")[1],
            repeated=int(all(counts([data[s][cell]], "natural", "guard")[1] for s in SEEDS)),
        )


def aggregate(rows, study, individual=False):
    for sample in SAMPLES:
        bank = external_cells(rows, sample)
        if len(bank) != len(study.CHANGES) * 32 or any(set(b) != set(study.METHODS) for b in bank.values()):
            raise ValueError("Incomplete paired replay.")
        sets = {n: (n,) for n in study.CHANGES} if individual else study.COHORTS
        for cohort, names in sets.items():
            cells = {k: b for k, b in bank.items() if k[0] in names}
            parts = dict(blocks(cells))
            if len(parts["ordinary"]) != 8 * len(names) or len(parts["stops"]) != 24 * len(names):
                raise ValueError("Incomplete cohort.")
            if cohort == "established":
                for g, keys in {**labels(), **prior.groups()}.items():
                    parts[g] = [b for k, b in cells.items() if k in keys]
                for t in (0.5, 0.4, 0.3, 0.2):
                    for k in ("all", 24, 36, 48):
                        parts[f"{k}_{t}"] = [b for cell, b in cells.items() if cell[2:] == (t, k)]
            for group, block in parts.items():
                for row in comparisons(block, study.METHODS):
                    yield dict(
                        sample=sample,
                        cohort="individual" if individual else cohort,
                        change=cohort if individual else "all",
                        group=group,
                        **row,
                    )


def matched(full, folds, phase, study):
    bank = external_cells(full + folds)
    for scheme, suffix in (("full", ""), ("refit", "_refit"), ("double", "_double")):
        for subset, names in (("matched", DOUBLE_NAMES), ("middle20", ("middle20",))):
            if scheme == "double" and subset == "middle20":
                continue
            cells = {k: v for k, v in bank.items() if k[0] in names}
            candidates = (
                study.FOLD_METHODS if suffix else tuple(m for m in study.FOLD_METHODS if m != "nested")
            )
            if phase == "history":
                candidates = COMPARED[:2]
            methods = tuple(m + suffix for m in candidates)
            for group, block in blocks(cells):
                for r in comparisons(block, methods):
                    yield dict(phase=phase, scheme=scheme, cohort=subset, group=group, **r)


def stability(rows, study):
    for scheme in ("refit", "double"):
        for method in study.FOLD_METHODS:
            subset = {
                key(r): r
                for r in rows
                if r["scheme"] == scheme and r["change"] in DOUBLE_NAMES and r["method"] == method
            }
            if len(subset) != 224:
                raise ValueError("Incomplete same-composition fit comparison.")
            for group, block in blocks(subset):
                yield {
                    "scheme": scheme,
                    "method": method,
                    "group": group,
                    "cells": len(block),
                    "mean_abs_shift_pp": fmean(abs(r["shift_pp"]) for r in block),
                    "mean_rms_shift_pp": fmean(r["rms_shift_pp"] for r in block),
                    "max_rms_shift_pp": max(r["rms_shift_pp"] for r in block),
                }


def diagnosis(rows):
    for r in rows:
        cell = key(r)
        if cell[0] in follow.ADDED:
            g = "additional"
        elif cell[0] in EXTRA:
            g = "challenge"
        elif cell[0] not in ESTABLISHED:
            g = "balanced"
        elif cell[-1] == "all":
            g = "loss48" if cell in labels()["loss48"] else "other152"
        else:
            g = "stops"
        db = abs(r["bias_pp"]) - abs(r["previous_bias"])
        dr = r["rmse_pp"] - r["previous_rmse"]
        outcome = (
            "gain" if max(db, dr) < 0 else "loss" if min(db, dr) > 0 else "same" if db == dr == 0 else "mixed"
        )
        yield dict(
            r,
            group=g,
            outcome=outcome,
            abs_bias_delta_pp=db,
            rmse_delta_pp=dr,
            mse_change=-r["mse"],
            variance_change=-r["mse"] - r["square_change"],
        )


def transitions(rows):
    bank = external_cells(rows)
    for group, keys in labels().items():
        for cell in sorted(keys):
            b = bank[cell]
            old, new = [counts([b], m, "guard")[1] for m in ("natural", "robust")]
            yield {
                "change": cell[0],
                "panel": cell[1],
                "target": cell[2],
                "group": group,
                "transition": (("neither", "new"), ("resolved", "retained"))[old][new],
                **{m + "_" + f: b[m][f] for m in COMPARED for f in ("bias_pp", "rmse_pp")},
            }


def build(study):
    def read(name):
        return prior.read(name) if name in prior.SHARED else load_csv(name, study.OUT)

    write = study.write
    single = tuple(m + "_refit" for m in study.FOLD_METHODS)
    double = tuple(m + "_double" for m in study.FOLD_METHODS)
    full = read("external")
    folds = read("excluded")
    write("history", history())
    write("aggregate", aggregate(full, study))
    write("compositions", aggregate(full, study, True))
    write("fold_summary", prior.exclusion(folds, single, double))
    write(
        "matched",
        [
            *matched(prior.read("external"), prior.read("excluded"), "history", study),
            *matched(full, folds, "replay", study),
        ],
    )
    write("stability", stability(read("movements"), study))
    write("transitions", transitions(full))
    write("diagnosis", diagnosis(read("pairs")))
    write(
        "uncertainty",
        prior.uncertainty(read("batches"), cohorts=study.COHORTS, compared=COMPARED, seeds=study.SEEDS),
    )
    panels = [r for family in SIZES for r in read(family)]
    for name, rows, scope, methods, n in [
        ("stops", panels, "xmc", ("pool",), 888),
        ("external_stops", full, "external", study.METHODS, len(study.CHANGES) * 8),
        ("refit_stops", folds, "refits", single, 64),
        ("double_stops", folds, "double", double, 56),
    ]:
        write(name, prior.stops(rows, scope, methods, n, compositions=len(study.CHANGES)))


if __name__ == "__main__":
    import sys

    build(initial if "--initial" in sys.argv else follow)
