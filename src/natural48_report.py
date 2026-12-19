"""Natural and stop-specific outcomes, historical decomposition and uncertainty."""

from collections import defaultdict
from functools import cache
from math import sqrt
from statistics import fmean

import pool48_report as old
from natural48_design import (
    CHANGES,
    COMPARED,
    ESTABLISHED,
    EXTRA,
    KNOWN,
    METHODS,
    OUT,
    SEEDS,
    write,
)
from response48_report import external_cells
from select48_report import SAMPLES, STOPS, key
from strata48_report import SIZES, counts, load_csv, measures

COHORTS = {
    "established": ESTABLISHED,
    "known": KNOWN,
    "outside_pilot": tuple(n for n in ESTABLISHED if n not in KNOWN),
    "without_middle": tuple(c for c in ESTABLISHED if c != "middle20"),
    "challenge": tuple(EXTRA),
    "combined": CHANGES,
    "previous": old.AGGREGATES["previous"],
    "earlier": old.AGGREGATES["earlier"],
}
REFITS = tuple(m + "_refit" for m in COMPARED)
DOUBLE = tuple(m + "_double" for m in COMPARED)
SHARED = (*SIZES, "budget", "cost", "summary", "proposals", "training")


def read(name):
    return old.read(name) if name in SHARED else load_csv(name, OUT)


@cache
def groups():
    cells = external_cells(old.read("guard_external"))
    exact = {k for k in cells if k[-1] in STOPS}
    losses = {k for k in exact if counts([cells[k]], "guard", "shrink")[1]}
    if (len(exact), len(losses)) != (600, 146):
        raise ValueError("Historical labels changed.")
    return dict(
        loss146=losses,
        other454=exact - losses,
        late45={k for k in losses if k[-1] == 48},
        **{k: v for k, v in old.groups().items() if k in ("focus9", "other33", "loss158")},
    )


def history(rows):
    banks = {s: external_cells(rows, s) for s in SAMPLES}
    for r in old.read("guard_pairs"):
        if r["reference"] != "shrink":
            continue
        cell = key(r)
        b = banks["pooled"][cell]
        yield dict(
            r,
            group="loss146" if cell in groups()["loss146"] else "other454",
            repeated=int(all(counts([banks[s][cell]], "guard", "shrink")[1] for s in SEEDS)),
            pool_bias=b["pool"]["bias_pp"],
            pool_rmse=b["pool"]["rmse_pp"],
            shift_pp=-r["diff"],
            variance_change=-r["mse"] - r["square_change"],
            mse_change=-r["mse"],
        )


def attribution(rows):
    # The 48-stop score is ordinary. Infer earlier contributions without using conditional samples.
    bank = external_cells(rows)
    for (name, panel, t, k), b in bank.items():
        if k != "all":
            continue
        ref, guard = b["shrink"], b["guard"]
        late = bank[name, panel, t, 48]
        weight = ref["stopped48"] / ref["trials"]
        a, g = ref["bias_pp"], guard["bias_pp"]
        shift = weight * (late["guard"]["bias_pp"] - late["shrink"]["bias_pp"])
        diff = abs(g) - abs(a)
        # Use the secant slope of absolute value to account for sign crossings.
        slope = diff / (g - a) if g != a else (a > 0) - (a < 0)
        yield {
            "change": name,
            "panel": panel,
            "target": t,
            "previous_bias": a,
            "bias_pp": g,
            "late_weight": weight,
            "late_shift_pp": shift,
            "early_shift_pp": g - a - shift,
            "abs_bias_delta_pp": diff,
            "late_contribution_pp": shift * slope,
            "early_contribution_pp": diff - shift * slope,
            "late_only_delta_pp": abs(a + shift) - abs(a),
        }


def comparisons(block, methods):
    for m in methods:
        rows = [b[m] for b in block]
        result = measures(rows)
        for ref in methods[:2]:
            w, l = counts(block, m, ref)
            same = sum(
                b[m]["bias_pp"] == b[ref]["bias_pp"] and b[m]["rmse_pp"] == b[ref]["rmse_pp"] for b in block
            )
            name = ref.split("_")[0]
            result.update({f"vs_{name}_wins": w, f"vs_{name}_losses": l, f"vs_{name}_same": same})
        yield dict(
            method=m,
            peak=max(r["peak"] for r in rows),
            boards=fmean(r["boards"] for r in rows),
            records=fmean(r["records"] for r in rows),
            **result,
        )


def blocks(cells):
    yield "ordinary", [b for k, b in cells.items() if k[-1] == "all"]
    yield "stops", [b for k, b in cells.items() if k[-1] in STOPS]
    for stop in STOPS:
        yield stop, [b for k, b in cells.items() if k[-1] == stop]


def aggregate(rows, individual=False):
    for sample in SAMPLES:
        bank = external_cells(rows, sample)
        if len(bank) != len(CHANGES) * 32 or any(set(b) != set(METHODS) for b in bank.values()):
            raise ValueError("Incomplete external results.")
        sets = {c: (c,) for c in CHANGES} if individual else COHORTS
        for name, choices in sets.items():
            cells = {k: b for k, b in bank.items() if k[0] in choices}
            parts = dict(blocks(cells))
            if len(parts["ordinary"]) != 8 * len(choices) or len(parts["stops"]) != 24 * len(choices):
                raise ValueError("Incomplete cell sets.")
            if name == "established":
                for group, labels in groups().items():
                    parts[group] = [b for k, b in cells.items() if k in labels]
                for t in (0.5, 0.4, 0.3, 0.2):
                    parts[f"ordinary_{t}"] = [b for k, b in cells.items() if k[2:] == (t, "all")]
            for group, block in parts.items():
                for r in comparisons(block, (*COMPARED, "offset", "early", "late", "taper", "select")):
                    yield dict(
                        sample=sample,
                        cohort="individual" if individual else name,
                        change=name if individual else "all",
                        group=group,
                        **r,
                    )


def exclusion(rows, refits=REFITS, double=DOUBLE):
    for sample in SAMPLES:
        cells = external_cells(rows, sample)
        for scheme, methods, names in (
            ("refit", refits, KNOWN),
            ("double", double, tuple(c for c in KNOWN if c != "middle20")),
        ):
            for change in ("all", *names):
                bank = {k: b for k, b in cells.items() if k[0] in names and change in ("all", k[0])}
                if len(bank) != 32 * (len(names) if change == "all" else 1):
                    raise ValueError("Incomplete refit evaluation.")
                for group, block in blocks(bank):
                    for stats in comparisons(block, methods):
                        yield dict(sample=sample, scheme=scheme, group=group, change=change, **stats)
            if scheme == "refit":
                for group, block in blocks({k: b for k, b in cells.items() if k[0] != "middle20"}):
                    for stats in comparisons(block, methods):
                        yield dict(
                            sample=sample,
                            scheme=scheme,
                            group="without_one" if group == "stops" else f"without_one_{group}",
                            change="middle20",
                            **stats,
                        )


def transitions(rows):
    """Keep the original labels separate from the two losses on identical new draws."""
    labels = groups()
    bank = external_cells(rows)
    for (name, panel, t, k), b in bank.items():
        cell = name, panel, t, k
        if k not in STOPS or name not in ESTABLISHED:
            continue
        before = counts([b], "guard", "shrink")[1]
        after = counts([b], "natural", "shrink")[1]
        yield dict(
            change=name,
            panel=panel,
            target=t,
            stop=k,
            group="loss146" if cell in labels["loss146"] else "other454",
            transition=(("neither", "new"), ("resolved", "retained"))[before][after],
            guard_loss=before,
            natural_loss=after,
            **{f"{m}_{f}": b[m][f] for m in COMPARED for f in ("bias_pp", "rmse_pp")},
        )


def diagnosis(rows):
    labels = groups()
    for r in rows:
        cell = key(r)
        g = "ordinary" if r["stop"] == "all" else "loss146" if cell in labels["loss146"] else "other454"
        if r["change"] in EXTRA:
            g = "new_ordinary" if r["stop"] == "all" else "new48"
        db = abs(r["bias_pp"]) - abs(r["previous_bias"])
        dr = r["rmse_pp"] - r["previous_rmse"]
        outcome = (
            "gain" if max(db, dr) < 0 else "loss" if min(db, dr) > 0 else "same" if db == dr == 0 else "mixed"
        )
        yield dict(
            **{f: r[f] for f in ("change", "panel", "target", "stop", "method", "reference")},
            group=g,
            outcome=outcome,
            abs_bias_delta_pp=db,
            rmse_delta_pp=dr,
            supported_gain=r["supported_gain"],
            supported_loss=r["supported_loss"],
            variance_change=-r["mse"] - r["square_change"],
            bias_square_change=r["square_change"],
            mse_change=-r["mse"],
        )


def stops(rows, scope, methods, n, *, compositions=None):
    from residual48_study import lower

    if compositions is None:
        compositions = len(CHANGES)
    family = 3 * n if scope in ("refits", "double") else 2664 + 24 * compositions
    for sample in SAMPLES:
        for method in methods:
            cells = [
                r for r in rows if r["sample"] == sample and r["method"] == method and r["stop"] in STOPS
            ]
            for stop in (*STOPS, "combined"):
                block = cells if stop == "combined" else [r for r in cells if r["stop"] == stop]
                if len(block) != (3 * n if stop == "combined" else n):
                    raise ValueError("Missing stop cells.")
                lows = [lower(r["hits"], r["trials"], family) for r in block]
                yield dict(
                    sample=sample,
                    scope=scope,
                    method=method,
                    stop=stop,
                    **measures(block),
                    global_low_pct=min(lows),
                    global95=sum(v >= 95 for v in lows),
                )


def uncertainty(rows, *, cohorts=COHORTS, compared=COMPARED, seeds=SEEDS):
    # Drop a matched block across all targets and windows. MCSE refers to simulation noise.
    by_block = defaultdict(list)
    labels = {(s, i) for s in seeds for i in range(5)}
    for r in rows:
        by_block[r["change"], r["panel"], r["target"], r["method"], r["sample"], r["batch"]].append(r)
    keys = {(c, p, t) for c, p, t, *_ in by_block}

    def estimate(cell, m, skip):
        values = [r for s, i in sorted(labels) if (s, i) != skip for r in by_block[*cell, m, s, i]]
        n = sum(r["trials"] for r in values)
        if n != (len(labels) - int(skip is not None)) * 10000:
            raise ValueError("Missing ordinary block.")
        return abs(sum(r["error_sum"] for r in values) / n), sqrt(sum(r["squares"] for r in values) / n)

    for cohort in ("established", "challenge", "combined"):
        cells = sorted(k for k in keys if k[0] in cohorts[cohort])
        for ref in compared[:2]:
            pairs = []
            for omitted in [None, *sorted(labels)]:
                diffs = [
                    [
                        a - b
                        for a, b in zip(
                            estimate(k, compared[-1], omitted), estimate(k, ref, omitted), strict=True
                        )
                    ]
                    for k in cells
                ]
                pairs.append([fmean(col) for col in zip(*diffs, strict=True)])
            for metric, (delta, *rest) in zip(("abs_bias", "rmse"), zip(*pairs, strict=True), strict=True):
                mean = fmean(rest)
                se = sqrt((len(rest) - 1) / len(rest) * sum((x - mean) ** 2 for x in rest))
                yield {
                    "cohort": cohort,
                    "method": compared[-1],
                    "reference": ref,
                    "metric": metric,
                    "cells": len(cells),
                    "delta_pp": delta,
                    "mcse_pp": se,
                    "min_delete_pp": min(rest),
                    "max_delete_pp": max(rest),
                }


def build():
    prior = old.read("guard_external")
    write("history", history(prior))
    write("attribution", attribution(prior))
    write("stops", stops([r for family in SIZES for r in old.read(family)], "xmc", ("pool",), 888))
    rows = read("external")
    refits = read("excluded")
    write("transitions", transitions(rows))
    write("aggregate", aggregate(rows))
    write("compositions", aggregate(rows, True))
    write("external_stops", stops(rows, "external", METHODS, len(CHANGES) * 8))
    write("fold_summary", exclusion(refits))
    write("refit_stops", stops(refits, "refits", REFITS, 64))
    write("double_stops", stops(refits, "double", DOUBLE, 56))
    write("diagnosis", diagnosis(read("pairs")))
    write("uncertainty", uncertainty(read("batches")))


if __name__ == "__main__":
    build()
