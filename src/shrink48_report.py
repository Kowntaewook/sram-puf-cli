"""Point error, coverage and composition sensitivity of matched post-stop estimates."""

import argparse
from functools import cache
from math import sqrt
from statistics import fmean

import joint48_report as history
import select48_report as previous
from response48_report import external_cells
from select48_report import SAMPLES, STOPS, key
from shrink48_design import CHANGES, COHORTS, OUT
from strata48_report import SIZES, budgets, by_cell, counts, load_csv, measures

XMC = ("taper", "select", "shrink")
EXTERNAL = ("partial", "taper", "margin", "select", "anchor", "shrink")
REFITS = ("select_refit", "shrink_refit")
AGGREGATES = {
    "previous": previous.AGGREGATES["previous"],
    "established": previous.CHANGES,
    "combined": CHANGES,
}


def read(name):
    return load_csv(name, OUT)


@cache
def groups():
    old = external_cells(previous.read("external"))
    tight = {k for k in old if k[2:] == (0.2, 36)}
    prior = previous.labels()
    focus = tight & prior["loss35"]
    if len(focus) != 9 or len(tight) != 42 or counts([old[k] for k in focus], "select", "taper")[1] != 9:
        raise ValueError("Historical selection labels changed.")
    return {
        "focus9": focus,
        "other33": tight - focus,
        "loss35": prior["loss35"],
        "prior207": prior["prior207"],
    }


def historical():
    for r in previous.read("pairs"):
        if r["reference"] == "taper" and key(r) in groups()["focus9"]:
            yield dict(
                r, mse_change=-r["mse"], initial_slope=-r["mse"] - r["increment_variance"] - r["diff"] ** 2
            )


def comparisons(bank, methods):
    for method in methods:
        rows = [b[method] for b in bank]
        stats = {"method": method, **measures(rows)}
        for ref in ("select", "margin", "taper", "anchor", "partial", "select_refit"):
            if ref in methods:
                win, loss = counts(bank, method, ref)
                stats[f"vs_{ref}_wins"] = win
                stats[f"vs_{ref}_losses"] = loss
        if "boards" in rows[0]:
            stats.update(
                peak=max(r["peak"] for r in rows),
                boards=fmean(r["boards"] for r in rows),
                records=fmean(r["records"] for r in rows),
            )
        yield stats


def xmc_summary(data):
    for sample in SAMPLES:
        for family, rows in data.items():
            bank = by_cell(rows, sample)
            if len(bank) != SIZES[family] or any(set(b) != set(XMC) for b in bank.values()):
                raise ValueError("Incomplete XMC replay.")
            sets = {"total": list(bank.values())}
            if family in ("complete", "deletion"):
                for name in ("loss3", "prior95"):
                    sets[name] = [b for k, b in bank.items() if k[1:] in history.groups()[name]]
            for group, block in sets.items():
                for r in comparisons(block, XMC):
                    yield dict(sample=sample, family=family, group=group, **r)


def stops(rows, scope, methods, n):
    from residual48_study import lower

    for sample in SAMPLES:
        for method in methods:
            cells = [
                r for r in rows if r["sample"] == sample and r["method"] == method and r["stop"] in STOPS
            ]
            for stop in (*STOPS, "combined"):
                block = cells if stop == "combined" else [r for r in cells if r["stop"] == stop]
                if len(block) != (3 * n if stop == "combined" else n):
                    raise ValueError("Missing stop cells.")
                global_min = min(
                    lower(r["hits"], r["trials"], 192 if scope == "refits" else 3216) for r in block
                )
                yield dict(
                    sample=sample,
                    scope=scope,
                    method=method,
                    stop=stop,
                    **measures(block),
                    global_low_pct=global_min,
                    excess_pp=fmean(max(0.0, r["coverage_pct"] - 95) for r in block),
                )


def aggregate(rows, by_change=False):
    fixed = groups()
    for sample in SAMPLES:
        bank = external_cells(rows, sample)
        if {k[0] for k in bank} != set(CHANGES) or any(not set(EXTERNAL) <= set(b) for b in bank.values()):
            raise ValueError("Incomplete external replay.")
        cohorts = COHORTS if by_change else {**COHORTS, **AGGREGATES}
        for cohort, names in cohorts.items():
            for choices in [(name,) for name in names] if by_change else [names]:
                cells = {k: b for k, b in bank.items() if k[0] in choices}
                blocks = {
                    "ordinary": [b for k, b in cells.items() if k[-1] == "all"],
                    "stops": [b for k, b in cells.items() if k[-1] in STOPS],
                }
                for stop in STOPS:
                    blocks[stop] = [b for k, b in cells.items() if k[-1] == stop]
                if any(
                    len(block) != len(choices) * (24 if g == "stops" else 8) for g, block in blocks.items()
                ):
                    raise ValueError("Unexpected composition size.")
                if not by_change:
                    for g, keys in fixed.items():
                        if keys <= cells.keys() and cohort == "established":
                            blocks[g] = [b for k, b in cells.items() if k in keys]
                for group, block in blocks.items():
                    for r in comparisons(block, EXTERNAL):
                        yield dict(
                            sample=sample,
                            cohort=cohort,
                            change=choices[0] if by_change else "all",
                            group=group,
                            **r,
                        )


def splits(bank):
    yield "stops", "all", list(bank.values())
    for k in STOPS:
        yield k, "all", [v for key, v in bank.items() if key[-1] == k]
    for name in COHORTS["known"]:
        yield "stops", name, [v for key, v in bank.items() if key[0] == name]
        # Diagnostic only. Leave a composition out of the summary of existing folds.
        yield "without_one", name, [v for key, v in bank.items() if key[0] != name]


def exclusion(pilot, rows):
    for sample in ("pilot", *SAMPLES):
        src = pilot if sample == "pilot" else rows
        methods = ("never", "margin", "anchor", *REFITS) if sample == "pilot" else (*EXTERNAL, *REFITS)
        bank = external_cells(
            [r for r in src if r["change"] in COHORTS["known"] and r["stop"] in STOPS], sample
        )
        if len(bank) != 192 or any(set(b) != set(methods) for b in bank.values()):
            raise ValueError("Missing exclusions.")
        for group, name, block in splits(bank):
            for method in methods:
                data = [b[method] for b in block]
                bias = fmean(abs(r["bias_pp"]) for r in data)
                rmse = fmean(r["rmse_pp"] for r in data)
                ref = [b["margin"] for b in block]
                sq = fmean(r["bias_pp"] ** 2 - u["bias_pp"] ** 2 for r, u in zip(data, ref, strict=True))
                mse = fmean(r["rmse_pp"] ** 2 - u["rmse_pp"] ** 2 for r, u in zip(data, ref, strict=True))
                win, loss = counts(block, method, "select_refit")
                a, b = counts(block, method, "margin")
                yield {
                    "sample": sample,
                    "group": group,
                    "change": name,
                    "method": method,
                    "cells": len(data),
                    "abs_bias_pp": bias,
                    "rmse_pp": rmse,
                    "coverage_min": min(r["coverage_pct"] for r in data),
                    "width_pp": fmean(r["width_pp"] for r in data),
                    "vs_select_refit_wins": win,
                    "vs_select_refit_losses": loss,
                    "vs_margin_wins": a,
                    "vs_margin_losses": b,
                    "bias_square_change": sq,
                    "variance_change": mse - sq,
                    "mse_change": mse,
                }


def sensitivity(pairs):
    for ref, new in zip(("select", "shrink"), REFITS, strict=True):
        bank = {key(r): r for r in pairs if r["method"] == new and r["reference"] == ref}
        if len(bank) != 192:
            raise ValueError("Missing paired refit predictions.")
        for group, name, rows in splits(bank):
            yield {
                "group": group,
                "change": name,
                "method": new,
                "reference": ref,
                "cells": len(rows),
                "rms_change_pp": sqrt(fmean(r["increment_variance"] + r["diff"] ** 2 for r in rows)),
                "abs_bias_delta_pp": fmean(abs(r["bias_pp"]) - abs(r["previous_bias"]) for r in rows),
                "rmse_delta_pp": fmean(r["rmse_pp"] - r["previous_rmse"] for r in rows),
            }


def build(only=None):
    from shrink48_study import write

    if only in (None, "xmc"):
        data = {f: read(f) for f in SIZES}
        write("summary", xmc_summary(data))
        write("stops", stops([r for rows in data.values() for r in rows], "xmc", XMC, 888))
        write("budget", budgets(read("cost")))
    if only in (None, "external"):
        rows = read("external")
        refits = read("excluded")
        write("history", historical())
        write("aggregate", aggregate(rows))
        write("compositions", aggregate(rows, True))
        write("external_stops", stops(rows, "external", EXTERNAL, 8 * len(CHANGES)))
        write("refit_stops", stops(refits, "refits", REFITS, 64))
        write("fold_summary", exclusion([dict(r, sample="pilot") for r in read("folds")], rows + refits))
        write("sensitivity", sensitivity(read("pairs")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("xmc", "external"))
    build(parser.parse_args().only)
