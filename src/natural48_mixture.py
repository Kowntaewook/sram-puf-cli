"""Paired scoring of all ordinary stops and independently sampled rare stops."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np

import natural48_design as original
from natural48_batch import predictions
from natural48_draw import matched, rare_draws
from pool48_batch import refits
from strata48_replay import LABELS, PREFIX, RARE, lower, prev
from taper48_pairs import paired


def family_sizes(design):
    return 64 * len(design.CHANGES), sum(len(design.schemes(name)) * 32 for name in design.CHANGES)


def replay(job):
    return evaluate(job, original, predictions)


def evaluate(job, design, predict, *, track_refits=False):
    """Use the same assignments, cap, costs and conditional sampling for each study."""
    name, i, (f, x), draw = job
    compared, methods_full = design.COMPARED, design.METHODS
    full_pairs, fold_cells = family_sizes(design)
    candidate = compared[-1]
    fold_methods = getattr(design, "FOLD_METHODS", compared)
    fold_pairs = 2 * fold_cells * (len(fold_methods) - 2)
    panel = LABELS[i]
    truth = f.mean()
    bank = defaultdict(lambda: np.zeros(10))
    folds = design.schemes(name)
    methods = methods_full + tuple(m + "_" + s for s in folds for m in fold_methods)
    comparisons = [(r, candidate) for r in compared[:2]]
    for scheme in folds:
        comparisons.extend(
            (r + "_" + scheme, m + "_" + scheme) for m in fold_methods[2:] for r in compared[:2]
        )
    all_errors = defaultdict(list)
    proposals = []
    batches = []
    movements = defaultdict(lambda: np.zeros(3))

    def score(s, t, ids, cols, required=None, batch=None):
        n = PREFIX[t]
        z = x[ids, cols]
        ns = prev.stops(z, t)
        if required is not None and (
            np.any(ns != required) or len(ns) != 3000 or np.any(np.diff(np.sort(ids, axis=1), axis=1) == 0)
        ):
            raise ValueError("Invalid conditional allocation.")
        kind = "ordinary" if required is None else "conditional"
        for k in (24, 36, 48):
            mask = ns == k
            if not mask.any():
                continue
            y = f[ids[mask, :n]]
            fold = {s: refits()[s, name, t, k] for s in folds}
            points = predict(y, z[mask, :k], len(f), t, k, fold)
            if track_refits:
                for scheme in folds:
                    for m in fold_methods:
                        base = m if m in methods_full else candidate
                        delta = points[m + "_" + scheme][0] - points[base][0]
                        stats = np.array([len(delta), delta.sum(), delta @ delta])
                        if required is None:
                            movements[t, "all", scheme, m] += stats
                        if ((t, k) in RARE) == (required is not None):
                            movements[t, k, scheme, m] += stats
            sd = y.std(1, ddof=1).sum()
            for method, (point, mid, h) in points.items():
                err = point - truth
                ok = np.isfinite(point) & np.isfinite(mid) & np.isfinite(h) & (h > 0)
                bank[s, t, k, method, kind] += np.array(
                    [
                        len(h),
                        (ok & (abs(mid - truth) <= h)).sum(),
                        (~ok).sum(),
                        err.sum(),
                        err @ err,
                        (2 * h).sum(),
                        sd,
                        (mid - truth > h).sum(),
                        (mid - truth < -h).sum(),
                        (abs(err) <= h).sum(),
                    ]
                )
            errors = np.column_stack([points[m][0] - truth for m in methods])
            if required is None:
                all_errors[t, "all"].append(errors)
                for m in compared:
                    e = errors[:, methods.index(m)]
                    batches.append(
                        {
                            "change": name,
                            "panel": panel,
                            "sample": s,
                            "batch": batch,
                            "target": t,
                            "stop": k,
                            "method": m,
                            "trials": len(e),
                            "error_sum": e.sum(),
                            "squares": e @ e,
                        }
                    )
            if ((t, k) in RARE) == (required is not None):
                all_errors[t, k].append(errors)

    for s in design.SEEDS:
        for b in range(5):
            ids, cols = prev.draw(len(f), design.seed(name, s) + 50 + b, 10000)
            for t in PREFIX:
                score(s, t, ids, cols, batch=b)
    for j, (t, k) in enumerate(RARE):
        for s, seed, ids, cols, proposed in draw(name, i, x, j):
            score(s, t, ids, cols, k)
            proposals.append(
                {
                    "change": name,
                    "panel": panel,
                    "sample": s,
                    "target": t,
                    "stop": k,
                    "seed": seed,
                    "proposals": proposed,
                    "accepted": len(ids),
                }
            )
    for_paired = []
    for (t, k), arrays in all_errors.items():
        data = np.vstack(arrays)
        for r, m in comparisons:
            count = full_pairs if m == candidate else fold_pairs
            for_paired.append(
                dict(
                    change=name,
                    panel=panel,
                    target=t,
                    stop=k,
                    reference=r,
                    method=m,
                    **paired(data[:, [methods.index(r), methods.index(m)]], count),
                )
            )
    table = []
    for sample in (*design.SEEDS, "pooled"):
        streams = list(design.SEEDS) if sample == "pooled" else [sample]
        for t, n in PREFIX.items():
            for m in methods:

                def get(k, kind, i=i, t=t, m=m, streams=streams):
                    return sum(bank[s, t, k, m, kind] for s in streams)

                regular = [get(k, "ordinary") for k in (24, 36, 48)]
                size = sum(v[0] for v in regular)
                if size != len(streams) * 5 * 10000:
                    raise ValueError("Incomplete ordinary sample.")
                counts = [int(v[0]) for v in regular]
                for k in ("all", 24, 36, 48):
                    kind = "conditional" if (t, k) in RARE else "ordinary"
                    part = get(k, kind) if k != "all" else sum(regular)
                    trials, hits, invalid, bias, squares, total_width, sd, above, below, symmetric = part
                    if not trials:
                        raise ValueError("Missing stratum.")
                    boards = (
                        max(n, k)
                        if k != "all"
                        else sum(max(n, j) * v for j, v in zip((24, 36, 48), counts)) / size
                    )
                    table.append(
                        {
                            "change": name,
                            "total": len(f),
                            "panel": panel,
                            "sample": sample,
                            "target": t,
                            "stop": k,
                            "method": m,
                            "kind": kind,
                            "trials": int(trials),
                            "hits": int(hits),
                            "invalid": int(invalid),
                            "coverage_pct": 100 * hits / trials,
                            "simultaneous_low_pct": lower(hits, trials, 8 if k == "all" else 24),
                            "bias_pp": bias / trials,
                            "rmse_pp": np.sqrt(squares / trials),
                            "width_pp": total_width / trials,
                            "sd_pp": sd / trials,
                            "above": int(above),
                            "below": int(below),
                            "centered_hits": int(symmetric),
                            "stopped24": counts[0],
                            "stopped36": counts[1],
                            "stopped48": counts[2],
                            "peak": max(n, k) if k != "all" else 48,
                            "boards": boards,
                            "records": 9 * n + 3 * (boards - n),
                        }
                    )
    outputs = (
        [r for r in table if r["method"] in methods_full],
        proposals,
        for_paired,
        [r for r in table if r["method"] not in methods_full],
        batches,
    )

    if track_refits:
        shifts = [
            {
                "change": name,
                "panel": panel,
                "target": t,
                "stop": k,
                "scheme": s,
                "method": m,
                "trials": int(n),
                "shift_pp": a / n,
                "rms_shift_pp": np.sqrt(b / n),
            }
            for (t, k, s, m), (n, a, b) in movements.items()
        ]
        return (*outputs, shifts)
    return outputs


def run(first, later, workers, draw=None, fast=True):
    if draw is None:
        draw = partial(rare_draws, fast=fast)
    run_study(first, later, workers, draw, original, matched, replay)


def run_study(first, later, workers, draw, design, match, worker, *, track_refits=False):
    full_pairs, fold_cells = family_sizes(design)
    frames = [prev.prepare(a)[:2] for a in (first, later)]
    jobs = [(name, i, frame, draw) for name in design.CHANGES for i, frame in enumerate(match(frames, name))]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tables = list(pool.map(worker, jobs))
    extra_keys = ("movements",) if track_refits else ()
    n_fold = len(getattr(design, "FOLD_METHODS", design.COMPARED))
    extra_sizes = (fold_cells * n_fold,) if track_refits else ()
    for key, parts, n in zip(
        ("external", "external_proposals", "pairs", "excluded", "batches", *extra_keys),
        zip(*tables, strict=True),
        (
            len(jobs) * 3 * 16 * len(design.METHODS),
            len(jobs) * 10,
            full_pairs + 2 * fold_cells * (n_fold - 2),
            fold_cells * 3 * n_fold,
            None,
            *extra_sizes,
        ),
        strict=True,
    ):
        rows = [row for block in parts for row in block]
        if n is not None and len(rows) != n:
            raise ValueError(f"Incomplete {key}")
        design.write(key, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    run(first, later, args.workers, fast=not args.portable)
