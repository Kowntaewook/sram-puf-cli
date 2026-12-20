"""Historical error decomposition, paired comparisons and stopping diagnostics."""

from functools import cache

import natural48_report as shared
import range48_design as design
import range48_follow as follow
import robust48_report as prior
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
from robust48_design import DOUBLE_NAMES, ESTABLISHED


def read(name, study=design):
    if name in shared.SHARED:
        return prior.read(name)
    if name in ("history", "gap", "parameters"):
        study = design
    return load_csv(name, study.OUT)


@cache
def groups():
    bank = external_cells(prior.read("external"))
    ordinary = {k for k in bank if k[0] in ESTABLISHED and k[-1] == "all"}
    loss = {k for k in ordinary if counts([bank[k]], "robust", "natural")[1]}
    if (len(ordinary), len(loss)) != (200, 56):
        raise ValueError("Historical groups changed.")
    return {"loss56": loss, "other144": ordinary - loss}


def history():
    rows = prior.read("external")
    banks = {s: external_cells(rows, s) for s in SAMPLES}
    for r in prior.read("pairs"):
        c = key(r)
        if (
            c[0] not in ESTABLISHED
            or c[-1] != "all"
            or r["reference"] != "natural"
            or r["method"] != "robust"
        ):
            continue
        late = banks["pooled"][(*c[:-1], 48)]
        b = banks["pooled"][c]
        freq = b["natural"]["stopped48"] / r["trials"]
        effect = freq * (late["robust"]["rmse_pp"] ** 2 - late["natural"]["rmse_pp"] ** 2)
        yield dict(
            r,
            group="loss56" if c in groups()["loss56"] else "other144",
            abs_bias_delta_pp=abs(r["bias_pp"]) - abs(r["previous_bias"]),
            rmse_delta_pp=r["rmse_pp"] - r["previous_rmse"],
            mse_change=-r["mse"],
            variance_change=-r["mse"] - r["square_change"],
            late_mse=effect,
            early_mse=-r["mse"] - effect,
            late_loss=counts([late], "robust", "natural")[1],
            shape_loss=counts([b], "shape", "natural")[1],
            damped_loss=counts([b], "damped", "natural")[1],
            repeated=int(all(counts([banks[s][c]], "robust", "natural")[1] for s in design.SEEDS)),
        )


def matched(full, folds, phase, study=design):
    cells = {k: b for k, b in external_cells(full + folds).items() if k[0] in DOUBLE_NAMES}
    for scheme in ("full", "refit", "double"):
        suffix = "" if scheme == "full" else "_" + scheme
        method = "nested" if suffix and phase == "history" else "robust"
        names = ("guard", method) if phase == "history" else study.FOLD_METHODS
        methods = [s + suffix for s in names]
        for group, block in blocks(cells):
            for r in comparisons(block, methods):
                # The prior nested fit is the robust baseline for omitted compositions.
                fields = {k.replace("vs_nested_", "vs_robust_"): v for k, v in r.items()}
                yield dict(phase=phase, scheme=scheme, group=group, **fields)


def gap():
    bank = external_cells(prior.read("external") + prior.read("excluded"))
    for c, b in bank.items():
        if c[0] not in DOUBLE_NAMES or c[-1] != "all":
            continue
        for scheme in ("full", "refit", "double"):
            suffix = "" if scheme == "full" else "_" + scheme
            left = "guard" + suffix
            right = "nested" + suffix if suffix else "robust"
            g, r = b[left], b[right]
            yield {
                "change": c[0],
                "panel": c[1],
                "target": c[2],
                "scheme": scheme,
                "group": "loss56" if c in groups()["loss56"] else "other144",
                "reference": left,
                "method": right,
                "previous_bias": g["bias_pp"],
                "bias_pp": r["bias_pp"],
                "abs_bias_delta_pp": abs(r["bias_pp"]) - abs(g["bias_pp"]),
                "rmse_delta_pp": r["rmse_pp"] - g["rmse_pp"],
            }


def aggregate(rows, individual=False, study=design):
    for sample in SAMPLES:
        bank = external_cells(rows, sample)
        if len(bank) != len(design.CHANGES) * 32 or any(set(b) != set(study.METHODS) for b in bank.values()):
            raise ValueError("Incomplete external replay")
        sets = {n: (n,) for n in design.CHANGES} if individual else design.COHORTS
        for name, choices in sets.items():
            cells = {k: b for k, b in bank.items() if k[0] in choices}
            parts = dict(blocks(cells))
            if name == "established":
                for group, labels in {**groups(), **prior.labels()}.items():
                    parts[group] = [b for k, b in cells.items() if k in labels]
                for t in (0.5, 0.4, 0.3, 0.2):
                    for k in ("all", 24, 36, 48):
                        parts[f"{k}_{t}"] = [b for c, b in cells.items() if c[2:] == (t, k)]
            for group, block in parts.items():
                for row in comparisons(block, study.METHODS):
                    yield dict(
                        sample=sample,
                        cohort="individual" if individual else name,
                        change=name if individual else "all",
                        group=group,
                        **row,
                    )


def transitions(full, candidate="range"):
    bank = external_cells(full)
    for group, keys in groups().items():
        for c in sorted(keys):
            b = bank[c]
            old, new = [counts([b], m, "natural")[1] for m in ("robust", candidate)]
            yield dict(
                change=c[0],
                panel=c[1],
                target=c[2],
                group=group,
                transition=(("neither", "new"), ("resolved", "retained"))[old][new],
                **{
                    m + "_" + f: b[m][f]
                    for m in ("natural", "robust", candidate)
                    for f in ("bias_pp", "rmse_pp")
                },
            )


def diagnosis(rows):
    for r in prior.diagnosis(rows):
        c = key(r)
        if c[0] in design.ADDED:
            r["group"] = "held"
        elif c[0] in ESTABLISHED and c[-1] == "all":
            r["group"] = "loss56" if c in groups()["loss56"] else "other144"
        yield r


def build(study=design):
    from functools import partial

    get = partial(read, study=study)
    write = study.write
    single = tuple(m + "_refit" for m in study.FOLD_METHODS)
    double = tuple(m + "_double" for m in study.FOLD_METHODS)
    full = get("external")
    folds = get("excluded")
    if study is design:
        write("history", history())
        write("gap", gap())
    write("aggregate", aggregate(full, study=study))
    write("compositions", aggregate(full, True, study))
    write("fold_summary", shared.exclusion(folds, single, double))
    write(
        "matched",
        [
            *matched(prior.read("external"), prior.read("excluded"), "history"),
            *matched(full, folds, "replay", study),
        ],
    )
    write("stability", prior.stability(get("movements"), study))
    write("transitions", transitions(full, study.COMPARED[-1]))
    write("diagnosis", diagnosis(get("pairs")))
    write(
        "uncertainty",
        shared.uncertainty(get("batches"), cohorts=study.COHORTS, compared=study.COMPARED, seeds=study.SEEDS),
    )
    panels = [r for family in SIZES for r in read(family)]
    for name, rows, scope, methods, n in [
        ("stops", panels, "xmc", ("pool",), 888),
        ("external_stops", full, "external", study.METHODS, len(design.CHANGES) * 8),
        ("refit_stops", folds, "refits", single, 64),
        ("double_stops", folds, "double", double, 56),
    ]:
        write(name, shared.stops(rows, scope, methods, n, compositions=len(design.CHANGES)))


if __name__ == "__main__":
    import sys

    build(follow if "--balanced" in sys.argv else design)
