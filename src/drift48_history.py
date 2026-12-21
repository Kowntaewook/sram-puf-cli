"""Replay the gate on the original balanced streams before reusing any old scores."""

import argparse
import csv
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import drift48 as rule
import range48_follow as old
from drift48_batch import diagnostics
from residual48_study import write
from strata48_replay import LABELS, PREFIX, RARE, prev


def rows(name):
    with (old.OUT / (name + ".csv")).open(newline="") as f:
        yield from csv.DictReader(f)


def reservations(name, i, x, j):
    t, k = RARE[j]
    for s, key, ids, cols, proposed in old.rare_draws(name, i, x, j):
        if not np.all(prev.stops(x[ids, cols], t) == k) or np.any(np.diff(np.sort(ids), axis=1) == 0):
            raise ValueError("Invalid conditional assignment.")
        yield s, key, ids[:, : PREFIX[t]], proposed


def check(job, rare=reservations):
    name, i, (f, x) = job
    records = defaultdict(list)

    def add(sample, t, stop, y, key=0, proposals=0):
        if len(y):
            se, core = diagnostics(y)
            records[sample, t, stop].append(
                (
                    len(y),
                    int(rule.choose(se, core, y.shape[1]).sum()),
                    se.min(),
                    core.min(),
                    se.sum(),
                    key,
                    proposals,
                )
            )

    for sample in old.SEEDS:
        for b in range(5):
            ids, cols = prev.draw(len(f), old.seed(name, sample) + 50 + b, 10000)
            z = x[ids, cols]
            for t, n in PREFIX.items():
                stops = prev.stops(z, t)
                for k in (24, 36, 48):
                    add(sample, t, k, f[ids[stops == k, :n]])
    result = []

    def record(s, t, k, kind, items):
        count, flips, se, core, sum_se, seeds, proposals = zip(*items, strict=True)
        result.append(
            {
                "change": name,
                "panel": LABELS[i],
                "sample": s,
                "target": t,
                "stop": k,
                "kind": kind,
                "trials": sum(count),
                "switches": sum(flips),
                "min_se_pp": min(se),
                "min_core_pp": min(core),
                "mean_sd_pp": sum(sum_se) * np.sqrt(PREFIX[t]) / sum(count),
                "seed": sum(seeds) or None,
                "proposals": sum(proposals) or None,
            }
        )

    for (s, t, k), items in records.items():
        record(s, t, k, "ordinary", items)
    records.clear()
    for j, (t, k) in enumerate(RARE):
        for s, key, ids, proposed in rare(name, i, x, j):
            add(s, t, k, f[ids], key, proposed)
            record(s, t, k, "conditional", records[s, t, k])
    return result


def validate(data):
    def key(r):
        return r["change"], r["panel"], r["sample"], float(r["target"]), int(r["stop"])

    archive = {
        key(r): r
        for r in rows("external")
        if r["method"] == "balanced" and r["sample"] != "pooled" and r["stop"] != "all"
    }
    proposals = {key(r): r for r in rows("external_proposals")}
    by_key = {(key(r), r["kind"]): r for r in data}
    if len(by_key) != len(data) or any(r["switches"] for r in data):
        raise ValueError("Duplicate rows or a route change. Reusing prior metrics is unsafe.")
    if len(archive) != len(old.CHANGES) * 2 * 2 * 12 or len(proposals) != len(old.CHANGES) * 2 * 2 * len(
        RARE
    ):
        raise ValueError("Incomplete reference.")
    for cell, ref in archive.items():
        ordinary = by_key.get((cell, "ordinary"))
        if (ordinary["trials"] if ordinary else 0) != int(ref["stopped" + ref["stop"]]):
            raise ValueError("Ordinary frequencies changed.")
        r = by_key[cell, ref["kind"]]
        if r["trials"] != int(ref["trials"]) or abs(r["mean_sd_pp"] - float(ref["sd_pp"])) > 1e-10:
            raise ValueError("The reservation stream changed.")
        if ref["kind"] == "conditional" and any(
            r[k] != int(proposals[cell][k]) for k in ("seed", "proposals")
        ):
            raise ValueError("Conditional stream changed.")
    result = []
    for name, m in (("external_stops", "balanced"), ("stops", "pool")):
        for r in rows(name):
            if r["sample"] != "pooled" or r["method"] != m or r["stop"] == "combined":
                continue
            k = int(r["stop"])
            group = [v for v in data if v["stop"] == k] if m == "balanced" else []
            result.append(
                dict(
                    scope=r["scope"],
                    method=m,
                    stop=k,
                    evidence="gate_replay" if group else "unchanged_route",
                    ordinary=sum(v["trials"] for v in group if v["kind"] == "ordinary"),
                    conditional=sum(v["trials"] for v in group if v["kind"] == "conditional"),
                    switches=sum(v["switches"] for v in group) if group else None,
                    **{
                        c: r[c]
                        for c in (
                            "cells",
                            "abs_bias_pp",
                            "rmse_pp",
                            "width_pp",
                            "coverage_min",
                            "global_low_pct",
                        )
                    },
                )
            )
    write("history", result, folder=rule.OUT)
    write("routing", data, folder=rule.OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    _, first, later = prev.authentimem(args.data)
    frames = [prev.prepare(p)[:2] for p in (first, later)]
    jobs = [(name, i, p) for name in old.CHANGES for i, p in enumerate(old.matched(frames, name))]
    with ProcessPoolExecutor(args.workers) as pool:
        validate([r for group in pool.map(check, jobs) for r in group])
