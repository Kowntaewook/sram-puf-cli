"""Matched comparison of interval width, coverage and point errors."""

import argparse
from functools import cache
from statistics import fmean

import joint48_report as history
import margin48_report as past
from select48_design import CELLS, CHANGES, COHORTS, DEFER, OUT
from strata48_report import SIZES, budgets, by_cell, counts, load_csv, measures

SAMPLES = ("fresh", "confirm", "pooled")
STOPS = (24, 36, 48)
XMC = ("taper", "margin", "select")
EXTERNAL = ("partial", "joint", "stable", "taper", "never", "defer40", "defer", "margin", "select")
AGGREGATES = {"previous": past.past.CHANGES, "established": past.CHANGES, "combined": CHANGES}


def key(r):
    return r["change"], r["panel"], r["target"], r["stop"]


@cache
def labels():
    bank = history.prior.external_cells(past.read("external"))
    keys = {k for k in bank if k[-1] in STOPS}
    loses = {k for k in keys if counts([bank[k]], "margin", "taper")[1]}
    wins = {k for k in keys if counts([bank[k]], "margin", "taper")[0]}
    supported = {key(r) for r in past.read("all_pairs") if r["supported_loss"]}
    if (len(keys), len(loses), len(wins), len(supported)) != (456, 35, 207, 19) or not supported <= loses:
        raise ValueError("The fixed margin groups changed.")
    return {
        "loss35": loses,
        "prior207": wins,
        "supported19": supported,
        "remaining421": keys - loses,
        "affected68": {k for k in keys if k[0] in AGGREGATES["previous"] and k[2:] in DEFER},
        **past.labels(),
    }


def read(name):
    return load_csv(name, OUT)


def comparisons(bank, methods):
    for method in methods:
        rows = [b[method] for b in bank]
        stats = {"method": method, **measures(rows)}
        for ref in ("margin", "defer", "taper", "joint", "stable", "partial"):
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
                global_min = min(lower(r["hits"], r["trials"], 3168) for r in block)
                yield dict(
                    sample=sample,
                    scope=scope,
                    method=method,
                    stop=stop,
                    **measures(block),
                    global_low_pct=global_min,
                    excess_pp=fmean(max(0.0, r["coverage_pct"] - 95) for r in block),
                )


def diagnosis(rows):
    for sample in SAMPLES:
        for k, b in history.prior.external_cells(rows, sample).items():
            name, panel, t, stop = k
            if stop == "all":
                continue
            for ref in ("taper", "margin", "defer"):
                yield dict(
                    sample=sample,
                    group=group(k),
                    change=name,
                    panel=panel,
                    target=t,
                    stop=stop,
                    **past.compare(b, ref, "select"),
                )


def group(k):
    return next((g for g in ("loss35", "prior207") if k in labels()[g]), "other")


def historical():
    old = past.read("external")
    paired = {key(r): r for r in past.read("all_pairs")}
    by_stream = [history.prior.external_cells(old, s) for s in SAMPLES]
    for k, b in by_stream[-1].items():
        if k[-1] == "all":
            continue
        x = paired[k]
        rows = {m: counts([c[k]], "margin", "taper")[1] for m, c in zip(SAMPLES, by_stream, strict=True)}
        original = k[0] in AGGREGATES["previous"]
        off = k[2:] in DEFER
        a = past.compare(b, "taper", "margin")
        yield dict(
            group=group(k),
            change=k[0],
            panel=k[1],
            target=k[2],
            stop=k[3],
            previous=int(original),
            defer36=int(off),
            **a,
            defer_abs_change=a["abs_gain_pp"] if off else 0.0,
            defer_rmse_change=a["rmse_gain_pp"] if off else 0.0,
            fresh_loss=rows["fresh"],
            confirm_loss=rows["confirm"],
            **{
                v: x[v]
                for v in ("increment_variance", "twice_covariance", "supported_gain", "supported_loss")
            },
        )


def collect(rows):
    for sample in SAMPLES:
        lose = labels()["loss35"]
        for cohort, names in AGGREGATES.items():
            for g in ("stops", "ordinary", "loss35", "prior207", 24, 36, 48):
                subset = [
                    r
                    for r in rows
                    if r["sample"] == sample
                    and r["change"] in names
                    and (
                        (g == "stops" and r["stop"] in STOPS)
                        or (g == "ordinary" and r["stop"] == "all")
                        or (g == "loss35" and key(r) in lose)
                        or (g == "prior207" and key(r) in labels()["prior207"])
                        or r["stop"] == g
                    )
                ]

                def pct(field, rows=subset):
                    return fmean(100 * r[field] / (r["trials"] - r["ties"]) for r in rows)

                yield {
                    "sample": sample,
                    "cohort": cohort,
                    "group": g,
                    "cells": len(subset),
                    "applied_pct": fmean(r["applied_pct"] for r in subset),
                    "accuracy_pct": fmean(r["accuracy_pct"] for r in subset),
                    "always_pct": pct("better_apply"),
                    "never_pct": pct("better_defer"),
                }


def aggregate(rows, by_change=False):
    for sample in SAMPLES:
        bank = history.prior.external_cells(rows, sample)
        if {k[0] for k in bank} != set(CHANGES) or any(not set(EXTERNAL) <= set(b) for b in bank.values()):
            raise ValueError("Incomplete external replay.")
        cohorts = COHORTS if by_change else {**COHORTS, **AGGREGATES}
        for cohort, names in cohorts.items():
            for choices in [(name,) for name in names] if by_change else [names]:
                cells = {k: b for k, b in bank.items() if k[0] in choices}
                groups = {
                    "ordinary": [b for k, b in cells.items() if k[-1] == "all"],
                    "stops": [b for k, b in cells.items() if k[-1] in STOPS],
                }
                for stop in STOPS:
                    groups[stop] = [b for k, b in cells.items() if k[-1] == stop]
                if any(
                    len(block) != len(choices) * (24 if g == "stops" else 8) for g, block in groups.items()
                ):
                    raise ValueError("Unexpected composition size.")
                if not by_change:
                    for g, keys in labels().items():
                        if keys <= cells.keys() and cohort == "established":
                            groups[g] = [b for k, b in cells.items() if k in keys]
                for group, block in groups.items():
                    for r in comparisons(block, EXTERNAL):
                        yield dict(
                            sample=sample,
                            cohort=cohort,
                            change=choices[0] if by_change else "all",
                            group=group,
                            **r,
                        )


def breakdown(rows, decisions, pairs):
    """Pooled within-stop diagnostics. Compare point errors with both original controls."""
    bank = history.prior.external_cells(rows)
    choice = {key(r): r for r in decisions if r["sample"] == "pooled"}
    matched = {(key(r), r["reference"]): r for r in pairs}
    for name, subset in (
        ("loss35", labels()["loss35"]),
        ("prior207", labels()["prior207"]),
        ("previous", {k for k in bank if k[0] in AGGREGATES["previous"]}),
        ("combined", set(bank)),
    ):
        for t, k in CELLS:
            keys = sorted(key for key in subset if key[2:] == (t, k))
            if not keys:
                continue
            base = [bank[key] for key in keys]
            for ref in ("taper", "margin", "defer"):
                values = [matched[key, ref] for key in keys]
                win, loss = counts(base, "select", ref)
                yield {
                    "group": name,
                    "target": t,
                    "stop": k,
                    "reference": ref,
                    "cells": len(keys),
                    "applied_pct": fmean(choice[key]["applied_pct"] for key in keys),
                    "accuracy_pct": fmean(choice[key]["accuracy_pct"] for key in keys),
                    "never_pct": fmean(
                        100 * choice[key]["better_defer"] / (choice[key]["trials"] - choice[key]["ties"])
                        for key in keys
                    ),
                    "wins": win,
                    "losses": loss,
                    "prior_losses": counts(base, "margin", ref)[1],
                    "abs_gain_pp": fmean(abs(r["previous_bias"]) - abs(r["bias_pp"]) for r in values),
                    "rmse_gain_pp": fmean(r["previous_rmse"] - r["rmse_pp"] for r in values),
                    "increment_variance": sum(r["increment_variance"] for r in values),
                    "twice_covariance": sum(r["twice_covariance"] for r in values),
                    "bias_square_change": sum(r["square_change"] for r in values),
                    "supported_gain": sum(r["supported_gain"] for r in values),
                    "supported_loss": sum(r["supported_loss"] for r in values),
                }


def build(only=None):
    from select48_study import write

    if only in (None, "xmc"):
        data = {f: read(f) for f in SIZES}
        write("summary", xmc_summary(data))
        write("stops", stops([r for rows in data.values() for r in rows], "xmc", XMC, 888))
        write("budget", budgets(read("cost")))
        write("history", historical())
    if only in (None, "external"):
        rows = read("external")
        write("aggregate", aggregate(rows))
        choices = read("decisions")
        write("selection", collect(choices))
        write("breakdown", breakdown(rows, choices, read("pairs")))
        write("compositions", aggregate(rows, True))
        write("diagnosis", diagnosis(rows))
        write("external_stops", stops(rows, "external", EXTERNAL, 8 * len(CHANGES)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("xmc", "external"))
    build(parser.parse_args().only)
