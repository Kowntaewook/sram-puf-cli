"""Paired M3 replays, measurement invoices and numerical stress tests."""

import argparse
import csv
from collections import defaultdict
from hashlib import sha256
from math import sqrt
from pathlib import Path
from statistics import fmean

import numpy as np
from scipy.stats import t as student

import drift48 as rule
import m3_48_study as base
from drift48_batch import select
from residual48_study import lower, write
from taper48_pairs import paired

PHASES = {"original": base.SEEDS, "repeat": {"fresh": 25005011, "confirm": 25005021}}
CACHE_HASH = "aa3dcaff21602734094bd78eb084c9143683e56b324ab2cd41698f58bc62e303"
T95 = {n: student.ppf(0.975, n - 1) for n in set(base.PREFIX.values())}


def rates(path):
    if path.is_dir():
        return base.source.load(path, 4)[1]
    if sha256(path.read_bytes()).hexdigest() != CACHE_HASH:
        raise ValueError("Expected the original local M3 cache or a directory of verified archives.")
    with np.load(path, allow_pickle=False) as z:
        return [z["first"], z["second"]]


def predict(y, z, total, t, k):
    if y.shape[1] != base.PREFIX[t] or z.shape != (len(y), k):
        raise ValueError("Supply only reserved means and reached triples.")
    p, mid, h = base.frozen.predictions(y, z, total, t, k)["balanced"]
    chosen, switched, fpc = select(y, total, (p, mid, h), initial=True)
    mean = y.mean(1)
    new_h = np.maximum(rule.FLOOR, rule.SCALE * fpc)

    def interval(point, center, half):
        return np.column_stack((point, center - half, center + half))

    out = {
        "balanced": interval(p, mid, h),
        "auto": chosen,
        "mean_t": interval(mean, mean, T95[y.shape[1]] * fpc),
        "mean_old_width": interval(mean, mean, h),
        "old_new_width": interval(p, mid, new_h),
    }
    for key, v in out.items():
        if (
            not np.isfinite(v).all()
            or np.any(v[:, 1] > v[:, 2])
            or (key != "mean_t" and np.any(v[:, 1] == v[:, 2]))
        ):
            raise ArithmeticError("Invalid point or interval.")
    return out, switched


def score(data, truth, family):
    p, left, right = data.T
    err = p - truth
    # Include endpoint ties after averaging identical board scores in different orders.
    hits = int(((left <= truth + rule.EPS) & (truth <= right + rule.EPS)).sum())
    n = len(err)
    return {
        "trials": n,
        "hits": hits,
        "coverage_pct": 100 * hits / n,
        "low_pct": lower(hits, n, family),
        "bias_pp": err.mean(),
        "abs_bias_pp": abs(err.mean()),
        "rmse_pp": np.sqrt(np.mean(err**2)),
        "width_pp": np.mean(right - left),
    }


def check_live(pairs, ids, cols, z, t, k, row, *, initial=True):
    n = base.PREFIX[t]
    data = {
        "prefix": [
            {"pairs_pct": pairs[j].tolist(), "triple": [i + 1 for i in base.boot.TRIPLES[c]], "mismatches": 0}
            for j, c in zip(ids[:n], cols[:n], strict=True)
        ],
        "continuation_pct": z[n:k].tolist(),
    }
    live = rule.calculate(data, len(pairs), t, k, initial=initial)
    np.testing.assert_allclose(
        [live[m] for m in ("verification_pct", "lower_pct", "upper_pct")], row, atol=1e-10, rtol=0
    )
    if (live["union_boards"], live["records"]) != (max(n, k), 9 * n + 3 * max(0, k - n)):
        raise ValueError("The measurement plan changed.")


def bounds(i, pairs):
    if pairs.shape != (154, 36) or not np.isfinite(pairs).all() or not np.all((0 <= pairs) & (pairs <= 100)):
        raise ValueError("Bad M3 panel.")
    f = pairs.mean(1)
    x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
    bound = base.se_bound(x, 24)
    if bound > min(base.TARGETS):
        raise ValueError("Use the general stopping design for this frame.")
    start, end = base.source.WINDOWS[i]
    window = f"{start:02d}_{end:02d}"
    for t in base.TARGETS:
        n = base.PREFIX[t]
        # A board mean equals its mean over triples. The same top-n bound applies.
        limit = base.se_bound(f[:, None], n)
        # If no n boards have identical scores the singleton guard also stays off.
        if np.min(np.ptp(np.lib.stride_tricks.sliding_window_view(np.sort(f), n), axis=1)) <= rule.EPS:
            raise ValueError("M3 permits a constant reservation.")
        if limit > rule.LIMIT:
            raise ValueError("Mean routing is not certain on this frame.")
        yield {
            "window": window,
            "target": t,
            "n": n,
            "stop_se_bound_pp": bound,
            "reserved_se_bound_pp": limit,
            "exact_rmse_pp": f.std(ddof=1) * sqrt(1 / n - 1 / len(f)),
            "stop": 24,
            "impossible": "36 48",
        }


def replay(pairs, i, phase, seeds, tables):
    f = pairs.mean(1)
    x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
    window = tables["bounds"][4 * i]["window"]
    obs = defaultdict(list)
    invoices = defaultdict(list)
    for sample, seed in seeds.items():
        for b in range(6):
            extra = b == 5
            key = base.block_seed(seed, i, 0 if extra else b, extra=extra)
            ids, cols, z = base.draw(x, key, base.BATCH * (2 if extra else 1))
            if np.any(base.prev.stops(z, min(base.TARGETS)) != 24):
                raise ValueError("Contradiction of stop bound.")
            if extra:
                # Exact rejection accepts every draw in the first proposal batch.
                ids, cols, z = (a[: base.CONDITIONAL] for a in (ids, cols, z))
            for t in base.TARGETS:
                if extra and (t, 24) not in base.RARE:
                    continue
                n = base.PREFIX[t]
                pred, switched = predict(f[ids[:, :n]], z[:, :24], len(f), t, 24)
                if not switched.all():
                    raise ValueError("Contradiction of routing bound.")
                if b == 0 or extra:
                    check_live(pairs, ids[0], cols[0], z[0], t, 24, pred["auto"][0])
                for method, values in pred.items():
                    obs[sample, t, extra, method].append(values)
                if not extra:
                    masks = base.requests(cols, np.full(len(ids), 24), t, key)
                    for m, mask in zip(("fixed46", "auto"), masks, strict=True):
                        invoices[sample, t, m].append(base.invoice(mask, base.source.WINDOWS[i][0]))
    methods = tuple(pred)
    for sample in (*seeds, "pooled"):
        group = tuple(seeds) if sample == "pooled" else (sample,)
        for t in base.TARGETS:
            tag = {"phase": phase, "window": window, "target": t, "sample": sample}
            for m in ("fixed46", "auto"):
                inv = np.concatenate([v for s in group for v in invoices[s, t, m]])
                boards, records, cycles = inv.mean(0)
                tables["cost"].append(
                    dict(
                        **tag,
                        method=m,
                        trials=len(inv),
                        peak=inv[:, 0].max(),
                        boards=boards,
                        records=records,
                        cycles=cycles,
                    )
                )
            for stop in ("all", 24):
                extra = (t, stop) in base.RARE
                cell = dict(**tag, stop=stop, kind="conditional" if extra else "ordinary")
                bank = {m: np.concatenate([v for s in group for v in obs[s, t, extra, m]]) for m in methods}
                for m, v in bank.items():
                    tables["cells"].append(
                        dict(
                            **cell,
                            method=m,
                            switches=len(v) if m == "auto" else None,
                            **score(v, f.mean(), 8 if stop == "all" else 24),
                        )
                    )
                if sample == "pooled":
                    err = np.column_stack([bank[m][:, 0] - f.mean() for m in ("balanced", "auto")])
                    tables["paired"].append(dict(**cell, **paired(err, 32)))


def summary(cells):
    groups = defaultdict(list)
    for r in cells:
        group = "natural" if r["stop"] == "all" else "24"
        groups[r["phase"], r["sample"], group, r["method"]].append(r)
    for (phase, sample, group, m), rows in groups.items():
        if len(rows) != 8:
            raise ValueError("Incomplete M3 comparison.")
        yield dict(
            phase=phase,
            sample=sample,
            group=group,
            method=m,
            cells=len(rows),
            **{k: fmean(r[k] for r in rows) for k in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct")},
            coverage_min=min(r["coverage_pct"] for r in rows),
            low_min=min(r["low_pct"] for r in rows),
            observed95=sum(r["coverage_pct"] >= 95 for r in rows),
            lower95=sum(r["low_pct"] >= 95 for r in rows),
        )


def verify_archive(tables):
    for name in ("natural", "stops", "cost"):
        with (base.OUT / (name + ".csv")).open(newline="") as src:

            def index(r):
                return (r["window"], float(r["target"]), r["sample"], r["method"])

            old = {
                index(r): r
                for r in csv.DictReader(src)
                if r["method"] in ("fixed46", "balanced") and (name != "stops" or r["stop"] == "24")
            }
        for r in tables["cost" if name == "cost" else "cells"]:
            if r["phase"] != "original":
                continue
            if name == "cost":
                key = (*index(r)[:3], "balanced" if r["method"] == "auto" else "fixed46")
                cols = ("trials", "peak", "boards", "records", "cycles")
            else:
                if r["method"] != "balanced" or (r["stop"] == "all") != (name == "natural"):
                    continue
                key = index(r)
                cols = ("trials", "hits", "bias_pp", "rmse_pp", "width_pp")
            ref = old.pop(key)
            np.testing.assert_allclose(
                [float(ref[c]) for c in cols], [r[c] for c in cols], atol=1e-10, rtol=0
            )
        if old:
            raise ValueError("Unmatched prior conditions.")


def scenarios(m3, auth):
    yield "minus3", m3 - 3
    yield "plus3", m3 + 3
    yield "expand", m3.mean() + 1.5 * (m3 - m3.mean())
    spike = m3.copy()
    spike[0] += 2
    yield "plus2_one", spike
    flat = np.full_like(m3, 3.7)
    yield "flat", flat
    bimodal = flat.copy()
    bimodal[:77] -= 0.2
    bimodal[77:] += 0.2
    yield "two_modes", bimodal
    for sd in (0.15, 0.50):
        yield f"auth_{sd:.2f}", auth.mean() + (auth - auth.mean()) * sd / auth.mean(1).std()
    extreme = flat.copy()
    extreme[0] += 10
    yield "plus10_one", extreme


def stress(m3, auth):
    for name, pairs in scenarios(m3, auth):
        f = pairs.mean(1)
        x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
        ids, cols, z = base.draw(x, 25006001, 20000)
        for t in base.TARGETS:
            ns = base.prev.stops(z, t)
            bank = defaultdict(list)
            switches = 0
            for k in base.SIZES:
                r = ns == k
                if not r.any():
                    continue
                a = np.flatnonzero(r)[0]
                pred, switched = predict(f[ids[r, : base.PREFIX[t]]], z[r, :k], len(f), t, k)
                switches += int(switched.sum())
                check_live(pairs, ids[a], cols[a], z[a], t, k, pred["auto"][0])
                for m in ("balanced", "auto", "mean_t"):
                    bank[m].append(pred[m])
                    yield dict(
                        scenario=name,
                        target=t,
                        stop=k,
                        sd_pp=f.std(),
                        method=m,
                        switches=int(switched.sum()) if m == "auto" else None,
                        **score(pred[m], f.mean(), 24),
                    )
            for m, groups in bank.items():
                yield dict(
                    scenario=name,
                    target=t,
                    stop="all",
                    sd_pp=f.std(),
                    method=m,
                    switches=switches if m == "auto" else None,
                    **score(np.vstack(groups), f.mean(), 8),
                )


def run(matrices, auth):
    base.verify_model()
    tables = defaultdict(list)
    for i, pairs in enumerate(matrices):
        tables["bounds"].extend(bounds(i, pairs))
        for phase, seeds in PHASES.items():
            replay(pairs, i, phase, seeds, tables)
    tables["summary"] = list(summary(tables["cells"]))
    verify_archive(tables)
    tables["stress"] = list(stress(matrices[0], auth))
    for name, rows in tables.items():
        write(name, rows, folder=rule.OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m3", type=Path, required=True)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    run(rates(args.m3), base.prev.authentimem(args.auth)[1])
