"""Matched fixed-panel comparison with separate conditional and ordinary assignments."""

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import numpy as np

import lean48 as rule
import lean48_audit as audit
import lean48_batch as batch
import lean48_design as design
from order48_study import base, cell, old, prev

WINDOWS = {"raw": 20, "held": 2, "extra": 2}


def measure(tables, d, tag, k, selected):
    mask = d["ns"] == k if k != "all" else np.ones(len(d["ns"]), bool)
    n = int(mask.sum())
    if n < 3000:
        raise ValueError("Insufficient conditional support.")
    info = {**tag, "stop": k}
    group = (
        "natural"
        if k == "all"
        else ("loss46" if audit.key(info) in selected and tag["phase"] == "raw" else "other")
    )
    info["group"] = group
    windows = WINDOWS[tag["phase"]]
    family = windows * (4 if k == "all" else 12)
    stats = {}
    for method in batch.METHODS:
        r = cell(d, method, k, group=group, **tag)
        r["low_pct"] = max(0.0, prev.lower(r["hits"], n, family))
        tables["cells"].append(r)
        stats[method] = r
    new = stats["lean48"]
    for ref in ("native48", "band48"):
        b = stats[ref]
        errors = np.column_stack([d["obs"][m][mask, 0] - d["truth"] for m in (ref, "lean48")])
        paired = prev.paired(errors, windows * 16)
        tables["paired"].append(dict(**info, reference=ref, **paired))
        bias = new["abs_bias_pp"] - b["abs_bias_pp"]
        rmse = new["rmse_pp"] - b["rmse_pp"]
        tables["changes"].append(
            dict(
                **info,
                reference=ref,
                abs_change_pp=bias,
                rmse_change_pp=rmse,
                both_lower=int(bias < 0 and rmse < 0),
                both_higher=int(bias > 0 and rmse > 0),
                supported_gain=paired["supported_gain"],
                supported_loss=paired["supported_loss"],
            )
        )
    tables["width"].append(
        dict(
            **info,
            trials=n,
            peak_count=int(d["moved"][mask].sum()),
            max_change_pp=max(abs(d["width_change"][mask])),
            width_pp=new["width_pp"],
        )
    )
    for name, v in d["controls"].items():
        e = v[mask] - d["truth"]
        tables["controls"].append(
            dict(
                **info,
                method=name,
                trials=n,
                bias_pp=e.mean(),
                abs_bias_pp=abs(e.mean()),
                rmse_pp=np.sqrt((e**2).mean()),
            )
        )


def case(i, p, refs, draws):
    name = design.NAMES[i]
    phase = "raw" if i < 20 else ("held" if i < 22 else "extra")
    scheme = design.scheme(i)
    tags = {"phase": phase, "scenario": name, "scheme": scheme}
    profiles = batch.features(p)
    selected = audit.losses()
    tables = defaultdict(list)
    a, b = design.draw.prev.draw(len(p), design.ORDINARY + i, 20000)
    for t in base.TARGETS:
        d = batch.evaluate(p, a, b, t, scheme, profiles, refs)
        bill = old.invoice(d, t, phase, name)
        counts = {f"stop{k}": int((d["ns"] == k).sum()) for k in base.SIZES}
        tables["cost"].append(dict(**bill, **counts, reference_records=refs["lean48"][1]))
        for k in ("all", 48):
            measure(tables, d, dict(**tags, target=t, kind="ordinary", proposals=len(a)), k, selected)
    x = p[:, base.boot.TRIPLE_PAIRS].mean(2)
    for (t, k), (u, v, n) in zip(design.draw.RARE + design.draw.EXTRA, draws(x, i), strict=True):
        if len(u) != 3000:
            raise ValueError("Incomplete early sample.")
        d = batch.evaluate(p, u, v, t, scheme, profiles, refs, stop=k)
        measure(tables, d, dict(**tags, target=t, kind="conditional", proposals=n), k, selected)
    return tables


def groups(rows):
    natural = [r for r in rows if r["stop"] == "all"]
    stops = [r for r in rows if r["stop"] != "all"]
    yield "natural", natural
    yield "stops", stops
    for k in (24, 36, 48):
        yield str(k), [r for r in stops if r["stop"] == k]
    if rows[0]["phase"] == "raw":
        for group in ("loss46", "other"):
            yield group, [r for r in stops if r["group"] == group]


def summarize(tables):
    tables["diagnosis"] = list(audit.explain())
    for phase, count in WINDOWS.items():
        for m in (*batch.METHODS, *batch.CONTROLS):
            control = m in batch.CONTROLS
            data = tables["controls" if control else "cells"]
            part = [r for r in data if r["phase"] == phase and r["method"] == m]
            if len(part) != 16 * count or len({audit.key(r) for r in part}) != len(part):
                raise ValueError("Missing assignments.")
            for group, rows in groups(part):
                info = {"phase": phase, "method": m, "group": group, "cells": len(rows)}
                values = {k: fmean(r[k] for r in rows) for k in ("abs_bias_pp", "rmse_pp")}
                if control:
                    tables["sensitivity"].append(dict(**info, **values))
                    continue
                if group == "loss46" and len(rows) != 46:
                    raise ValueError("Check loss group.")
                tables["summary"].append(
                    dict(
                        **info,
                        **values,
                        width_pp=fmean(r["width_pp"] for r in rows),
                        coverage_pct=fmean(r["coverage_pct"] for r in rows),
                        minimum_pct=min(r["coverage_pct"] for r in rows),
                        simultaneous_min_pct=min(r["low_pct"] for r in rows),
                        pass95=sum(r["coverage_pct"] >= 95 for r in rows),
                    )
                )


def collect(panels, compute):
    if panels.shape != (24, 345, 36):
        raise ValueError("Expected 24 windows and 345 boards.")
    base.verify_model()
    tables = defaultdict(list)
    sources = {}
    for i, name in enumerate(("early", "late")):
        sources[name] = batch.archive(panels[i])
        for method, (ref, cost) in sources[name].items():
            tables["history"].append(
                {
                    "scheme": name,
                    "method": method,
                    "boards": len(ref),
                    "records": cost,
                    "saved_pct": 100 * (1 - cost / (9 * len(ref))),
                    "mean_pct": ref.mean(),
                }
            )
    for i, p in enumerate(panels):
        for view, rows in compute(i, p, sources[design.scheme(i)]).items():
            tables[view].extend(rows)
    summarize(tables)
    return tables


def follow(panels, *, fast=False):
    """Exploratory repeat of the sole joint loss on new conditional assignments."""
    p = panels[2]
    inverse = None
    if fast:
        from margin48_inverse import invert

        inverse = invert
    a, b, n = design.draw.conditional(
        p[:, base.boot.TRIPLE_PAIRS].mean(2), 0.3, 24, 54007001, 30000, inverse=inverse
    )
    d = batch.evaluate(p, a, b, 0.3, "late", batch.features(p), batch.archive(panels[1]), stop=24)
    e = np.column_stack([d["obs"][m][:, 0] - d["truth"] for m in ("native48", "lean48")])
    r = cell(d, "lean48", 24)
    return [
        dict(
            scenario=design.NAMES[2],
            target=0.3,
            stop=24,
            proposals=n,
            coverage_pct=r["coverage_pct"],
            **prev.paired(e, 1),
        )
    ]


def save(tables):
    if set(tables) != set(rule.VIEWS):
        raise ValueError("Incomplete reports.")
    for view, rows in tables.items():
        if not rows or any(isinstance(x, float) and not np.isfinite(x) for r in rows for x in r.values()):
            raise ValueError("Invalid values in " + view)
        prev.write(view, rows, folder=rule.OUT)


def run(path, fast=False):
    from functools import partial

    compute = partial(case, draws=partial(design.conditional, fast=fast))
    panels = design.frames(path)
    tables = collect(panels, compute)
    tables["follow"] = follow(panels, fast=fast)
    save(tables)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    parser.add_argument("--fast", action="store_true", help="Use the optional compiled CDF lookup.")
    args = parser.parse_args()
    run(args.auth, args.fast)
