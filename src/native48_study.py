"""Compare native48 and its frozen predecessor on identical observation schedules."""

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import numpy as np

import native48 as rule
import native48_batch as batch
import native48_draw as draws
import native48_windows as windows
import order48_study as old
from order48_study import base, prev

# Separate simultaneous families for natural and stop-conditional coverage.
FAMILIES = {"raw": (80, 240), "held": (8, 24), "compressed": (20, 40)}


def score(tables, d, tag, k, view, *, primary=True):
    mask = d["ns"] == k if k != "all" else np.ones(len(d["ns"]), bool)
    session = tag["phase"]
    methods = batch.METHODS if view == "raw" else (*batch.METHODS, "order48")
    metrics = {m: old.cell(d, m, k, **tag) for m in methods}
    for r in metrics.values():
        family = FAMILIES[session][int(k != "all")]
        r["low_pct"] = max(0.0, prev.lower(r["hits"], r["trials"], family))
        tables[view].append(dict(**r, primary=int(primary)))
    if not primary:
        return
    if mask.sum() < draws.COUNT:
        raise ValueError("Insufficient primary support.")
    info = {**tag, "stop": k}
    after = metrics["native48"]
    before = metrics["band48"]
    db = after["abs_bias_pp"] - before["abs_bias_pp"]
    dr = after["rmse_pp"] - before["rmse_pp"]
    tables["changes"].append(
        dict(
            **info,
            abs_bias_change_pp=db,
            rmse_change_pp=dr,
            both_lower=int(db < 0 and dr < 0),
            both_higher=int(db > 0 and dr > 0),
            coverage_change_pp=after["coverage_pct"] - before["coverage_pct"],
        )
    )
    errors = np.column_stack([d["obs"][m][mask, 0] - d["truth"] for m in batch.METHODS])
    family = sum(FAMILIES[session])
    tables["paired"].append(dict(**info, **prev.paired(errors, family)))
    tables["width"].append(
        dict(
            **info,
            trials=mask.sum(),
            active=d["active"][mask].sum(),
            moved=d["moved"][mask].sum(),
            max_change_pp=np.max(abs(d["width_change"][mask])),
        )
    )
    if view == "raw":
        for m in batch.CONTROLS:
            e = d[m][mask] - d["truth"]
            tables["ablation"].append(
                dict(
                    **info,
                    method=m,
                    trials=len(e),
                    bias_pp=e.mean(),
                    abs_bias_pp=abs(e.mean()),
                    rmse_pp=np.sqrt((e**2).mean()),
                )
            )


def invoice(tables, d, t, phase, name):
    bill = old.old.invoice(d, t, phase, name)
    counts = {f"stop{k}": (d["ns"] == k).sum() for k in base.SIZES}
    tables["cost"].append(dict(**bill, **counts))


def raw_case(tables, p, i, get):
    name = windows.LABELS[i]
    scheme = windows.scheme(i)
    phase = "raw" if i < 20 else "held"
    tags = {"phase": phase, "scenario": name, "scheme": scheme}
    x = p[:, base.boot.TRIPLE_PAIRS].mean(2)
    f = p.mean(1)
    tables["sensitivity"].append(
        dict(
            **tags,
            truth_pct=f.mean(),
            sd_pp=f.std(),
            original_band=int(((f - p.min() > 0.25) & (f - p.min() < 0.50)).sum()),
            source_pct=rule.params(scheme)[0],
        )
    )
    a, b = draws.ordinary(i)
    for t in base.TARGETS:
        d = batch.evaluate(p, a, b, t, scheme)
        invoice(tables, d, t, phase, name)
        for k in old.old.stops(d):
            score(
                tables,
                d,
                dict(**tags, target=t, kind="ordinary", proposals=len(a)),
                k,
                "raw",
                primary=k in ("all", 48),
            )
    for j, (t, k) in enumerate(draws.RARE + draws.EXTRA):
        u, v, n = get(x, i, j)
        if len(u) != draws.COUNT:
            raise ValueError("Incomplete early sample.")
        d = batch.evaluate(p, u, v, t, scheme, stop=k)
        score(tables, d, dict(**tags, target=t, kind="conditional", proposals=n), k, "raw")


def compressed_cases(tables, frames, conditional):
    sampled = conditional(frames)
    for i, frame in enumerate(frames[:20]):
        name, scheme = windows.LABELS[i], windows.scheme(i)
        p = prev.previous.compress(frame)
        tags = {"phase": "compressed", "scenario": name, "scheme": scheme, "target": 0.2}
        a, b = old.old.draw_block(p, 47007001)
        d = batch.evaluate(p, a, b, 0.2, scheme, sim=True)
        invoice(tables, d, 0.2, "compressed", name)
        for k in old.old.stops(d):
            score(
                tables,
                d,
                dict(**tags, kind="ordinary", proposals=len(a)),
                k,
                "compressed",
                primary=k in ("all", 24),
            )
        u, v, n = sampled[name]
        if len(u) != 3000:
            raise ValueError("Insufficient compressed draws.")
        r = batch.evaluate(p, u, v, 0.2, scheme, sim=True, stop=36)
        score(tables, r, dict(**tags, kind="conditional", proposals=n), 36, "compressed")


def summarize(tables):
    for phase, (natural_count, count) in FAMILIES.items():
        rows = [
            r
            for r in tables["compressed" if phase == "compressed" else "raw"]
            if r["phase"] == phase and r["primary"]
        ]
        for m in batch.METHODS:
            part = [r for r in rows if r["method"] == m]
            stops = [r for r in part if r["stop"] != "all"]
            if (
                len(stops) != count
                or len(part) != natural_count + count
                or len({(r["scenario"], r["target"], r["stop"]) for r in part}) != len(part)
            ):
                raise ValueError("Check primary cells.")
            groups = {"natural": [r for r in part if r["stop"] == "all"], "stops": stops}
            groups.update({str(k): [r for r in stops if r["stop"] == k] for k in base.SIZES})
            for key, g in groups.items():
                if g:
                    yield dict(
                        phase=phase,
                        method=m,
                        group=key,
                        cells=len(g),
                        **{
                            f: fmean(r[f] for r in g)
                            for f in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct")
                        },
                        minimum_pct=min(r["coverage_pct"] for r in g),
                        simultaneous_min_pct=min(r["low_pct"] for r in g),
                        pass95=sum(r["coverage_pct"] >= 95 for r in g),
                    )


def slices(rows, controls):
    """Exploratory contrast of the nine windows containing record 01 with the other eleven."""
    first = {"records_01_09", *(f"drop_{j:02d}" for j in range(2, 10))}
    for name, keep in (("with_01", True), ("without_01", False)):
        for group in ("natural", "stops"):
            for method in (*batch.METHODS, *batch.CONTROLS):
                data = rows if method in batch.METHODS else controls
                subset = [
                    r
                    for r in data
                    if r["phase"] == "raw"
                    and int(r.get("primary", 1))
                    and r["method"] == method
                    and (r["scenario"] in first) == keep
                    and (r["stop"] == "all") == (group == "natural")
                ]
                if len(subset) != (36 if keep else 44) * (1 if group == "natural" else 3):
                    raise ValueError("Missing recording window.")
                yield {
                    "window": name,
                    "group": group,
                    "method": method,
                    "cells": len(subset),
                    "abs_bias_pp": fmean(float(r["abs_bias_pp"]) for r in subset),
                    "rmse_pp": fmean(float(r["rmse_pp"]) for r in subset),
                }


def collect(frames, get, simdraw, shared, archive):
    import native48_audit as audit

    base.verify_model()
    tables = defaultdict(list)
    for i, p in enumerate(frames):
        raw_case(tables, p, i, get)
    compressed_cases(tables, frames, simdraw)
    tables["summary"] = list(summarize(tables))
    tables["slices"] = list(slices(tables["raw"], tables["ablation"]))
    audit.diagnose(tables, frames, shared)
    audit.replay(tables, frames, archive)
    tables["stress"] = list(audit.compare_six(tables))
    return tables


def run(path, fast):
    frames = np.concatenate([windows.prior.panels(path), windows.held(path)])
    cache = {}

    def get(x, i, j):
        if j < len(draws.RARE):
            return draws.early(x, i, j, fast=fast)
        if i not in cache:
            cache.clear()
            cache[i] = draws.direct(x, i)
        return cache[i][draws.EXTRA[j - len(draws.RARE)]]

    tables = collect(frames, get, windows.compressed_draws, windows.prior.shared_rare, prev.previous.rare)
    save(tables)


def save(tables):
    for view, rows in tables.items():
        if not rows or any(isinstance(v, float) and not np.isfinite(v) for r in rows for v in r.values()):
            raise ValueError("Invalid table " + view)
        prev.write(view, rows, folder=rule.OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", required=True, type=Path)
    parser.add_argument("--fast", action="store_true", help="Use the optional compiled CDF lookup.")
    args = parser.parse_args()
    run(args.auth, args.fast)
