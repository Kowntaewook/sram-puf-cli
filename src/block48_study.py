"""Regenerate the inventory comparisons after checking inventory and calibration."""

import argparse
from collections import defaultdict
from math import sqrt
from pathlib import Path
from statistics import NormalDist, fmean

import numpy as np

import block48 as live
import block48_batch as batch
import block48_design as plan
import lean48_design as raw
from order48_study import prev

FIRST = {raw.NAMES[2], *raw.NAMES[4:12]}
FIELDS = ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct", "excess_pp", "deficit_pp")


def source(path):
    import h5py

    frames = raw.frames(path)
    with h5py.File(path, "r") as mat:
        found = [
            (name, int(chip.removeprefix("Chip")))
            for parts in mat["sram"].values()
            for name, part in parts.items()
            for chip, record in part.items()
            if "RTNV" in record
        ]
    parts = [
        f"{name}{i + 1}"
        for name, count in (("AMI", 3), ("CY", 5), ("IDT", 6), ("ISSI", 5), ("REA", 4))
        for i in range(count)
    ]
    expected = [(parts[i // 15], number) for i, number in enumerate(live.NUMBER)]
    if found != expected:
        raise ValueError("The chip numbers or iteration order changed.")
    return frames


def verify(frames):
    if frames.shape != (24, 345, 36) or not np.isfinite(frames).all():
        raise ValueError("Expected 24 verified windows.")
    rows = [{k: str(v) for k, v in row.items()} for row in plan.plans(frames[:4])]
    if rows != live.read("plans"):
        raise ValueError("Frozen counts differ from development calculations.")


def diagnose(frames):
    # Project the variance on the original sizes to isolate the effect of splitting.
    y = frames[:4].mean(2)
    w = frames[:4, :, batch.baseline.TRIPLES].mean(3).var(2)
    for n, b in plan.CONFIGS:
        for m in live.MODES:
            spec, _ = live.allocation(m, n, b)
            parts = []
            for g, (label, counts) in enumerate(spec):
                between = 0.0
                short = 0.0
                for ids, (a, c) in zip(live.groups(g, label), counts, strict=True):
                    size = len(ids)
                    q = a + c
                    between += size**2 * (1 / q - 1 / size) * y[:, ids].var(1, ddof=1).mean() / 345**2
                    short += size**2 * c * w[:, ids].mean() / q**2 / 345**2
                parts.append(
                    {
                        "method": m,
                        "reserved": n,
                        "paid": b,
                        "part": live.old.STRATA[g],
                        "split": label,
                        "between": between,
                        "short": short,
                        "total": between + short,
                    }
                )
            total = sum(r["total"] for r in parts)
            for r in parts:
                yield {**r, "share_pct": 100 * r["total"] / total}


def summarize(rows):
    return {
        "cells": len(rows),
        **{f: fmean(r[f] for r in rows) for f in FIELDS},
        "root_mean_mse_pp": sqrt(fmean(r["rmse_pp"] ** 2 for r in rows)),
        "mean_bias_sq": fmean(r["bias_pp"] ** 2 for r in rows),
        "mean_variance": fmean(r["rmse_pp"] ** 2 - r["bias_pp"] ** 2 for r in rows),
        "minimum_pct": min(r["coverage_pct"] for r in rows),
        "simultaneous_min_pct": min(r["low_pct"] for r in rows),
        "pass95": sum(int(r["coverage_pct"] >= 95) for r in rows),
    }


def archived():
    for item in live.old.read("cells"):
        if item["method"] not in ("quota48", "lean48", "even"):
            continue
        r = {k: live.old.typed(k, v) for k, v in item.items()}
        if r["method"] == "quota48":
            r["method"] = "archived"
        r["repeat"] = 0
        yield r


def aggregates(tables):
    sets = defaultdict(list)
    cells = defaultdict(dict)

    def add(r, label):
        sets[r["repeat"], r["phase"], label, r["method"]].append(r)

    for r in [*tables["cells"], *archived()]:
        k = r["stop"]
        slot = cells[r["repeat"], r["phase"], r["scenario"], r["target"], k]
        if r["method"] in slot:
            raise ValueError("Duplicate cell.")
        slot[r["method"]] = r
        if k == "all":
            add(r, "natural")
            continue
        add(r, "stops")
        add(r, str(k))
        if r["phase"] == "raw":
            add(r, "with01" if r["scenario"] in FIRST else "without01")
            add(r, "dev4" if r["scenario"] in raw.NAMES[:4] else "other16")
    for r in tables["paid"]:
        add(r, "paid")
        add(r, "paid" + str(r["stop"]))
    for (repeat, phase, label, method), rows in sorted(sets.items()):
        tables["summary"].append(
            {"repeat": repeat, "phase": phase, "group": label, "method": method, **summarize(rows)}
        )
    for (repeat, phase, name, t, k), methods in cells.items():
        r = methods["block48"]
        for other, ref in methods.items():
            if other == "block48":
                continue
            a, x, w = (r[f] - ref[f] for f in FIELDS[:3])
            if other in {"quota48", "archived"} and w > 1e-10:
                raise ValueError("Width cap exceeded.")
            tables["changes"].append(
                {
                    "repeat": repeat,
                    "phase": phase,
                    "scenario": name,
                    "target": t,
                    "stop": k,
                    "reference": other,
                    "abs_change_pp": a,
                    "rmse_change_pp": x,
                    "width_change_pp": w,
                    "both_lower": int(a < 0 and x < 0),
                    "both_higher": int(a > 0 and x > 0),
                }
            )


def jobs():
    for repeat in (0, 1):
        for i in range(24):
            yield i, repeat, 0
    for permutation in range(1, 5):
        for i in range(4):
            yield i, 0, permutation


def case(frames, i, repeat, permutation):
    p = frames[i]
    if permutation:
        order = np.random.default_rng(65007000 + permutation).permuted(np.arange(345).reshape(23, 15), axis=1)
        p = p[order.ravel()]
    return [batch.replay(i, p, t, raw.NAMES[i], repeat, permutation) for t in sorted(live.old.PREFIX)]


def collect(frames, compute=case):
    verify(frames)
    tables = defaultdict(list)
    tables["diagnosis"] = list(diagnose(frames))
    old = {(r["scenario"], float(r["target"])): r for r in live.old.read("cost") if r["design"] == "pilot"}
    for i, repeat, permutation in jobs():
        for rows, actual, checks, cost in compute(frames, i, repeat, permutation):
            if permutation:
                for label, results in (("stops", rows), ("paid", actual)):
                    for r in results:
                        if r["stop"] != "all":
                            tables["stress"].append({"permutation": permutation, "group": label, **r})
                continue
            if not repeat:
                previous = old[raw.NAMES[i], cost["target"]]
                if any(
                    abs(float(previous[key]) - v) > 1e-10
                    for key, v in cost.items()
                    if key not in ("phase", "scenario", "repeat")
                ):
                    raise ValueError("Different pilot, cost or size.")
            for r in checks:
                family = (20 if i < 20 else 2) * {"natural": 4, "stops": 12, "paid": 11}[r["group"]]
                r["mse_upper"] = r["mse_delta"] + NormalDist().inv_cdf(1 - 0.05 / family) * r["delta_se"]
            tables["cells"].extend(rows)
            tables["paid"].extend(actual)
            tables["precision"].extend(checks)
            tables["cost"].append(cost)
    if len(tables["cells"]) != 2304 or len(tables["paid"]) != 1584 or len(tables["cost"]) != 192:
        raise ValueError("Incomplete inventory study.")
    aggregates(tables)
    return tables


def save(tables):
    if set(tables) != set(live.VIEWS) - {"plans"}:
        raise ValueError("Incomplete reports.")
    for view, rows in tables.items():
        if not rows or any(isinstance(x, float) and not np.isfinite(x) for r in rows for x in r.values()):
            raise ValueError("Invalid values in " + view)
        prev.write(view, rows, folder=live.OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    save(collect(source(args.auth)))
