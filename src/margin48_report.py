"""Matched comparison of interval width, coverage and point errors."""

import argparse
from statistics import fmean

import joint48_report as history
import taper48_report as past
from margin48_external import CHANGES, COHORTS
from margin48_groups import labels
from margin48_method import OUT
from strata48_report import SIZES, budgets, by_cell, counts, load_csv, measures

SAMPLES = ("fresh", "confirm", "pooled")
STOPS = (24, 36, 48)
XMC = ("joint", "taper", "margin")
EXTERNAL = (
    "partial",
    "tilt_free",
    "stable",
    "joint",
    "taper",
    "rollback",
    "point_only",
    "centered",
    "width_only",
    "margin",
)
REFERENCES = {"loss47": "joint", "loss8": "partial"}


def read(name):
    return load_csv(name, OUT)


def comparisons(bank, methods):
    for method in methods:
        rows = [b[method] for b in bank]
        stats = {"method": method, **measures(rows)}
        for ref in ("taper", "joint", "stable", "partial", "tilt_free"):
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
                global_min = min(lower(r["hits"], r["trials"], 3120) for r in block)
                yield dict(
                    sample=sample,
                    scope=scope,
                    method=method,
                    stop=stop,
                    **measures(block),
                    global_low_pct=global_min,
                    excess_pp=fmean(max(0.0, r["coverage_pct"] - 95) for r in block),
                )


def compare(block, ref, method):
    a, b = block[ref], block[method]
    delta = b["rmse_pp"] ** 2 - a["rmse_pp"] ** 2
    square = b["bias_pp"] ** 2 - a["bias_pp"] ** 2
    return {
        "reference": ref,
        "method": method,
        "trials": b["trials"],
        "previous_bias": a["bias_pp"],
        "bias_pp": b["bias_pp"],
        "previous_rmse": a["rmse_pp"],
        "rmse_pp": b["rmse_pp"],
        "abs_gain_pp": abs(a["bias_pp"]) - abs(b["bias_pp"]),
        "rmse_gain_pp": a["rmse_pp"] - b["rmse_pp"],
        "mse_change": delta,
        "bias_square_change": square,
        "variance_change": delta - square,
        "previous_width": a["width_pp"],
        "width_pp": b["width_pp"],
        "previous_coverage": a["coverage_pct"],
        "coverage_pct": b["coverage_pct"],
        "above": b["above"],
        "below": b["below"],
    }


def diagnosis(rows, historical=False):
    for sample in SAMPLES:
        bank = history.prior.external_cells(rows, sample)
        for key, block in bank.items():
            name, panel, t, k = key
            if k == "all":
                continue
            group = next((g for g in REFERENCES if key in labels()[g]), "other")
            cohort = next(g for g, names in COHORTS.items() if name in names)
            if historical and group == "other":
                continue
            for ref in (
                (REFERENCES[group],) if historical else ("taper", "joint", "stable", "partial", "tilt_free")
            ):
                yield dict(
                    sample=sample,
                    cohort=cohort,
                    group=group,
                    change=name,
                    panel=panel,
                    target=t,
                    stop=k,
                    **compare(block, ref, "taper" if historical else "margin"),
                )


def aggregate(rows, by_change=False):
    for sample in SAMPLES:
        bank = history.prior.external_cells(rows, sample)
        if {k[0] for k in bank} != set(CHANGES) or any(not set(EXTERNAL) <= set(b) for b in bank.values()):
            raise ValueError("Incomplete external replay.")
        cohorts = COHORTS if by_change else {**COHORTS, "previous": past.CHANGES, "combined": CHANGES}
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
                        if keys <= cells.keys() and (
                            cohort not in ("previous", "combined")
                            or (cohort == "previous" and g in ("loss47", "prior143"))
                        ):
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


def sensitivity(rows):
    """Exploratory deferral where both pilot batches showed higher mean RMSE.

    Only exact stops can be recombined from these tables. The natural pool
    includes independent observations absent from the conditional rows.
    """
    for sample in SAMPLES:
        bank = history.prior.external_cells(rows, sample)
        for key, block in bank.items():
            t, k = key[-2:]
            block["defer"] = block["width_only" if t in (0.2, 0.4) and k == 36 else "margin"]
        sets = {"combined": CHANGES, "previous": past.CHANGES, "extra": COHORTS["extra"]}
        selected = {
            g: [b for key, b in bank.items() if key[0] in names and key[-1] in STOPS]
            for g, names in sets.items()
        }
        for g in ("loss47", "loss8", "loss7", "loss11", "loss13", "prior143", "loss25", "loss19"):
            selected[g] = [b for key, b in bank.items() if key in labels()[g]]
        for g, block in selected.items():
            for result in comparisons(block, ("taper", "joint", "stable", "partial", "margin", "defer")):
                yield dict(sample=sample, group=g, **result)


def build(only=None):
    from margin48_study import write

    if only in (None, "xmc"):
        data = {f: read(f) for f in SIZES}
        write("summary", xmc_summary(data))
        write("stops", stops([r for rows in data.values() for r in rows], "xmc", XMC, 888))
        write("budget", budgets(read("cost")))
        write("history", diagnosis(past.read("external"), True))
    if only in (None, "external"):
        rows = read("external")
        write("aggregate", aggregate(rows))
        write("sensitivity", sensitivity(rows))
        write("compositions", aggregate(rows, True))
        write("diagnosis", diagnosis(rows))
        write("external_stops", stops(rows, "external", EXTERNAL, 8 * len(CHANGES)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("xmc", "external"))
    build(parser.parse_args().only)
