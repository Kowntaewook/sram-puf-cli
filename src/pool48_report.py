"""Point error, coverage and composition sensitivity of matched post-stop estimates."""

import argparse
from functools import cache
from statistics import fmean

import joint48_report as history
import shrink48_report as previous
from pool48_design import CHANGES, COHORTS, OUT
from response48_report import external_cells
from select48_report import SAMPLES, STOPS, key
from strata48_report import SIZES, budgets, by_cell, counts, load_csv, measures

XMC = ("select", "shrink", "pool")
EXTERNAL = ("partial", "taper", "margin", "select", "shrink", "fixed", "pool")
REFITS = tuple(m + "_refit" for m in XMC)
DOUBLE = tuple(m + "_double" for m in XMC)
AGGREGATES = {
    "previous": previous.AGGREGATES["previous"],
    "earlier": previous.AGGREGATES["established"],
    "established": previous.CHANGES,
    "combined": CHANGES,
    "without_middle": tuple(name for name in CHANGES if name != "middle20"),
    "outside_pilot": tuple(name for name in CHANGES if name not in COHORTS["known"]),
}


def read(name):
    return load_csv(name, OUT)


@cache
def groups():
    old = external_cells(previous.read("external"))
    keys = {k for k in old if k[-1] in STOPS}
    losses = {k for k in keys if counts([old[k]], "shrink", "select")[1]}
    if (len(keys), len(losses)) != (552, 158):
        raise ValueError("Historical losses changed.")
    tight = previous.groups()
    return {
        "loss158": losses,
        "other394": keys - losses,
        "focus9": tight["focus9"],
        "other33": tight["other33"],
        "other31": {k for k in tight["other33"] if k[0] != "middle20"},
    }


def historical():
    src = previous.read("external")
    banks = {s: external_cells(src, s) for s in SAMPLES}
    g = groups()
    for r in previous.read("pairs"):
        if (r["reference"], r["method"]) != ("select", "shrink"):
            continue
        k = key(r)
        old = banks["pooled"][k]
        a = old["anchor"]
        yield dict(
            r,
            group="loss158" if k in g["loss158"] else "other394",
            tight=next((s for s in ("focus9", "other33") if k in g[s]), "none"),
            anchor_bias=a["bias_pp"],
            anchor_rmse=a["rmse_pp"],
            anchor_loss=counts([old], "anchor", "select")[1],
            repeated=int(all(counts([banks[s][k]], "shrink", "select")[1] for s in ("fresh", "confirm"))),
            mse_change=-r["mse"],
            variance_change=-r["mse"] - r["square_change"],
            fitted_mse_change=r["rmse_pp"] ** 2 - a["rmse_pp"] ** 2,
        )


def comparisons(bank, methods):
    for method in methods:
        rows = [b[method] for b in bank]
        stats = {"method": method, **measures(rows)}
        for ref in ("select", "shrink", "margin", "taper", "fixed", "partial", *REFITS[:2], *DOUBLE[:2]):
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
                    lower(
                        r["hits"],
                        r["trials"],
                        3 * n if scope in ("refits", "double") else 2664 + 24 * len(CHANGES),
                    )
                    for r in block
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


def aggregate(rows, by_change=False, methods=EXTERNAL):
    fixed = groups()
    for sample in SAMPLES:
        bank = external_cells(rows, sample)
        if {k[0] for k in bank} != set(CHANGES) or any(set(methods) != set(b) for b in bank.values()):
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
                    for r in comparisons(block, methods):
                        yield dict(
                            sample=sample,
                            cohort=cohort,
                            change=choices[0] if by_change else "all",
                            group=group,
                            **r,
                        )


def exclusion(rows, single=REFITS, double=DOUBLE):
    for sample in SAMPLES:
        cells = external_cells(rows, sample)
        for scheme, methods, size in (("refit", single, 192), ("double", double, 168)):
            bank = {k: b for k, b in cells.items() if k[-1] in STOPS and methods[0] in b}
            if len(bank) != size or any(not set(methods) <= set(b) for b in bank.values()):
                raise ValueError("Missing exclusion data.")
            for group, name, block in previous.splits(bank):
                if scheme == "double" and name == "middle20":
                    continue
                for stats in comparisons(block, methods):
                    common = {k.replace("_" + scheme + "_", "_"): v for k, v in stats.items()}
                    yield dict(sample=sample, scheme=scheme, group=group, change=name, **common)


def sensitivity(rows, single=REFITS, double=DOUBLE):
    # Same evaluation cells and assignments. The only change is removing middle20 from training.
    for sample in SAMPLES:
        bank = {k: b for k, b in external_cells(rows, sample).items() if k[-1] in STOPS and DOUBLE[0] in b}
        for group, name, block in previous.splits(bank):
            if name == "middle20" or group == "without_one":
                continue
            for method, ref, new in zip([m.split("_")[0] for m in single], single, double, strict=True):

                def delta(field, b, ref=ref, new=new):
                    return abs(b[new][field]) - abs(b[ref][field])

                win, loss = counts(block, new, ref)
                yield {
                    "sample": sample,
                    "group": group,
                    "change": name,
                    "method": method,
                    "cells": len(block),
                    "abs_bias_delta_pp": fmean(delta("bias_pp", b) for b in block),
                    "rmse_delta_pp": fmean(delta("rmse_pp", b) for b in block),
                    "mean_abs_point_shift_pp": fmean(
                        abs(b[new]["bias_pp"] - b[ref]["bias_pp"]) for b in block
                    ),
                    "wins": win,
                    "losses": loss,
                }


def diagnosis(pairs):
    """Join to labels fixed by the previous experiment, irrespective of current outcomes."""
    g = groups()
    for r in pairs:
        cell = key(r)
        group = next((tag for tag in ("loss158", "other394") if cell in g[tag]), "new48")
        tight = next((tag for tag in ("focus9", "other33") if cell in g[tag]), "none")
        bias = abs(r["bias_pp"]) - abs(r["previous_bias"])
        rmse = r["rmse_pp"] - r["previous_rmse"]
        outcome = "gain" if max(bias, rmse) < 0 else "loss" if min(bias, rmse) > 0 else "mixed"
        yield dict(
            **{k: r[k] for k in ("change", "panel", "target", "stop", "method", "reference")},
            group=group,
            tight=tight,
            outcome=outcome,
            abs_bias_delta_pp=bias,
            rmse_delta_pp=rmse,
            bias_square_change=r["square_change"],
            variance_change=-r["mse"] - r["square_change"],
            mse_change=-r["mse"],
            supported_gain=r["supported_gain"],
            supported_loss=r["supported_loss"],
        )


def build(only=None):
    from pool48_study import write

    if only in (None, "xmc"):
        data = {f: read(f) for f in SIZES}
        write("summary", xmc_summary(data))
        write("stops", stops([r for rows in data.values() for r in rows], "xmc", XMC, 888))
        write("budget", budgets(read("cost")))
    if only in (None, "external"):
        write("history", historical())
    for phase in ("external", "guard"):
        if only not in (None, phase):
            continue
        follow = phase == "guard"
        prefix = "guard_" if follow else ""
        rows = read(prefix + "external")
        refits = read(prefix + "excluded")
        methods = EXTERNAL + (("guard",) if follow else ())
        single = REFITS + (("guard_refit",) if follow else ())
        double = DOUBLE + (("guard_double",) if follow else ())
        write(prefix + "diagnosis", diagnosis(read(prefix + "pairs")))
        write(prefix + "aggregate", aggregate(rows, methods=methods))
        write(prefix + "compositions", aggregate(rows, True, methods))
        write(prefix + "external_stops", stops(rows, "external", methods, 8 * len(CHANGES)))
        write(prefix + "refit_stops", stops(refits, "refits", single, 64))
        write(prefix + "double_stops", stops(refits, "double", double, 56))
        write(prefix + "fold_summary", exclusion(refits, single, double))
        write(prefix + "sensitivity", sensitivity(refits, single, double))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("xmc", "external", "guard"))
    build(parser.parse_args().only)
