"""Regenerate the fixed-inventory study. Raw inputs stay in the evaluator."""

import argparse
import csv
from collections import defaultdict
from functools import partial
from pathlib import Path
from statistics import fmean

import numpy as np

import quota48 as rule
import quota48_audit as audit
import quota48_batch as batch
import quota48_design as allocation
import quota48_replay as replay
from order48_study import base, prev

design = replay.design
METRICS = ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct", "excess_pp", "deficit_pp")
METHODS = ("lean48", "simple", *rule.MODES)


def verify(frames):
    if frames.shape != (24, 345, 36) or not np.isfinite(frames).all():
        raise ValueError("Expected all RTNV evaluation windows.")
    with (rule.OUT.parent / "residual48" / "audit.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    expected = [
        f"{maker}{i + 1}"
        for maker, count in zip(("AMI", "CY", "IDT", "ISSI", "REA"), (3, 5, 6, 5, 4), strict=True)
        for i in range(count)
    ]
    if [r["part"] for r in rows] != expected or any(
        r["devices"] != "15" or r["condition"] != "RTNV" for r in rows
    ):
        raise ValueError("Unrecognized inventory.")
    strata = [r["maker"] if r["maker"] in {"IDT", "REA"} else r["part"] for r in rows for _ in range(15)]
    if strata != [rule.STRATA[j] for j in rule.LABELS]:
        raise ValueError("Check part order.")
    plans = [{k: str(v) for k, v in r.items()} for r in allocation.plans(frames[:4])]
    if plans != rule.read("plans") or base.PREFIX != rule.PREFIX:
        raise ValueError("Inconsistent frozen protocol.")


def cost_rows(i, p, old, new):
    a, c = replay.draws.prev.draw(len(p), replay.ORDINARY + i, 20000)
    selected = p[:, base.boot.TRIPLE_PAIRS].mean(2)[a, c]
    for label, invoices in (("original", old), ("pilot", new)):
        for item in sorted(invoices, key=lambda r: r["target"]):
            t = item["target"]
            n = rule.PREFIX[t]
            if label == "original":
                ns = replay.draws.prev.stops(selected, t)
                counts = {k: int((ns == k).sum()) for k in batch.STOPS}
            else:
                counts = {k: item[f"stop{k}"] for k in batch.STOPS}
            b = sum(max(n, k) * v for k, v in counts.items()) / 20000
            reads = 9 * n + 3 * (b - n)
            if (
                sum(counts.values()) != 20000
                or item["peak"] > 48
                or abs(b - item["boards"]) + abs(reads - item["records"]) > 1e-9
            ):
                raise ValueError("Inconsistent ordinary invoice.")
            yield {
                **{f: item[f] for f in ("phase", "scenario", "target")},
                "design": label,
                "reserved": n,
                "peak": item["peak"],
                "boards": b,
                "records": item["records"],
                **{f"stop{k}": v for k, v in counts.items()},
                **{f"paid{k}": sum(v for s, v in counts.items() if max(n, s) == k) for k in (24, 30, 36, 48)},
            }


def add_summaries(tables):
    sets = defaultdict(list)
    by_key = {}
    for r in tables["cells"]:
        key = audit.key(r)
        m = r["method"]
        if (key, m) in by_key:
            raise ValueError("Duplicate cell.")
        by_key[key, m] = r
        groups = [r["group"]]
        if r["stop"] != "all":
            groups.extend(("stops", str(r["stop"])))
            if r["phase"] == "raw":
                groups.append("dev4" if r["scenario"] in design.NAMES[:4] else "other16")
        for group in set(groups):
            sets[r["phase"], group, m].append(r)
    if len(by_key) != 24 * 4 * 4 * len(METHODS):
        raise ValueError("Incomplete replay.")
    for (phase, group, method), rows in sorted(sets.items()):
        tables["summary"].append(
            dict(
                phase=phase,
                group=group,
                method=method,
                cells=len(rows),
                **{f: fmean(r[f] for r in rows) for f in METRICS},
                minimum_pct=min(r["coverage_pct"] for r in rows),
                simultaneous_min_pct=min(r["low_pct"] for r in rows),
                pass95=sum(int(r["coverage_pct"] >= 95) for r in rows),
            )
        )
    for (key, m), r in by_key.items():
        if m not in rule.MODES:
            continue
        for ref in ("lean48", "simple", "even"):
            if ref == m:
                continue
            baseline = by_key[key, ref]
            a, x, w = (r[f] - baseline[f] for f in METRICS[:3])
            tables["changes"].append(
                {
                    **{k: r[k] for k in ("phase", "scenario", "target", "stop", "group", "method")},
                    "reference": ref,
                    "abs_change_pp": a,
                    "rmse_change_pp": x,
                    "width_change_pp": w,
                    "coverage_change_pp": r["coverage_pct"] - baseline["coverage_pct"],
                    "both_higher": int(a > 0 and x > 0),
                    "both_lower": int(a < 0 and x < 0),
                }
            )
    for r in tables["precision"]:
        r["lean_rmse_pp"] = by_key[audit.key(r), "lean48"]["rmse_pp"]
        r["bound_above_lean"] = int(r["optimistic_rmse_pp"] > r["lean_rmse_pp"])


def collect(frames, original, new):
    verify(frames)
    tables = defaultdict(list)
    tables["diagnosis"] = list(audit.diagnosis())
    losses = {audit.key(r) for r in tables["diagnosis"]}
    history = {
        name: replay.lean48_batch.archive(frames[j])["lean48"][1] for j, name in enumerate(("early", "late"))
    }
    for i, p in enumerate(frames):
        rows, old_bills = original(i, p)
        new_bills = []
        for values, precision, bill in new(i, p):
            rows.extend(values)
            new_bills.append(bill)
            tables["precision"].extend(precision)
        tables["cost"].extend(cost_rows(i, p, old_bills, new_bills))
        merged = batch.merged_stop(i, p)
        for r in rows:
            phase, scenario, t, k = audit.key(r)
            if scenario != design.NAMES[i] or r["trials"] < 3000 or t not in rule.PREFIX:
                raise ValueError("Unexpected assignment count or window.")
            family = (20 if phase == "raw" else 2) * (4 if k == "all" else 12)
            r["low_pct"] = max(0.0, prev.lower(r["hits"], r["trials"], family))
            r["deficit_pp"] = max(0.0, 95 - r["coverage_pct"])
            r["reference_records"] = history[design.scheme(i)] if r["method"] == "lean48" else 0
            r["group"] = (
                "natural"
                if k == "all"
                else (
                    "held"
                    if phase == "held"
                    else (
                        ("loss86" if phase == "raw" else "loss9")
                        if audit.key(r) in losses
                        else ("other154" if phase == "raw" else "other15")
                    )
                )
            )
            tables["cells"].append(r)
            if r["method"] in rule.MODES and k != "all" and (t, k) != (0.2, 24):
                v = merged[r["method"]] if (t, k) == (0.2, 36) else r
                paid = max(rule.PREFIX[t], k)
                family = 11 * (20 if phase == "raw" else 2)
                tables["paid"].append(
                    {
                        "phase": phase,
                        "scenario": scenario,
                        "target": t,
                        "stop": paid,
                        "method": r["method"],
                        "trials": v["trials"],
                        "hits": v["hits"],
                        "coverage_pct": v["coverage_pct"],
                        "low_pct": max(0.0, prev.lower(v["hits"], v["trials"], family)),
                        "abs_bias_pp": v["abs_bias_pp"],
                        "rmse_pp": v["rmse_pp"],
                        "width_pp": v["width_pp"],
                    }
                )
    add_summaries(tables)
    return tables


def save(tables):
    if set(tables) != set(rule.VIEWS) - {"plans"}:
        raise ValueError("Incomplete tables.")
    for view, rows in tables.items():
        if not rows or any(isinstance(x, float) and not np.isfinite(x) for r in rows for x in r.values()):
            raise ValueError("Invalid numbers in " + view)
        prev.write(view, rows, folder=rule.OUT)


def run(path, fast=False):
    base.verify_model()
    frames = design.frames(path)
    get = partial(replay.conditional, fast=fast)

    def original(i, p):
        refs = replay.lean48_batch.archive(frames[int(design.scheme(i) == "late")])
        return replay.compare(i, p, refs, get)

    def new(i, p):
        return [batch.replay(i, p, t, design.NAMES[i]) for t in sorted(rule.PREFIX)]

    save(collect(frames, original, new))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    parser.add_argument("--fast", action="store_true", help="Use the optional compiled CDF lookup.")
    args = parser.parse_args()
    run(args.auth, args.fast)
