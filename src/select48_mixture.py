"""Paired scoring of all ordinary stops and independently sampled rare stops."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np

from select48_batch import METHODS, REFERENCES, predictions
from select48_design import CHANGES, SEEDS
from select48_design import seed as get_seed
from select48_draw import matched, rare_draws
from select48_study import write
from strata48_replay import LABELS, PREFIX, RARE, lower, prev
from taper48_pairs import paired


def replay(job):
    name, i, (f, x), draw = job
    panel = LABELS[i]
    truth = f.mean()
    bank = defaultdict(lambda: np.zeros(10))
    decisions = defaultdict(lambda: np.zeros(6, dtype=np.int64))
    all_errors = defaultdict(list)
    proposals = []

    def score(s, t, ids, cols, required=None):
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
            points, apply = predictions(y, z[mask, :k], len(f), t, k)
            # Compare the two candidate losses only after the choice.
            old, new = [abs(points[m][0] - truth) for m in ("taper", "margin")]
            better = new < old
            less = old < new
            decisions[s, t, k, kind] += np.array(
                [len(y), apply.sum(), better.sum(), less.sum(), (better & apply).sum(), (less & ~apply).sum()]
            )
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
            if ((t, k) in RARE) != (required is not None):
                continue
            all_errors[t, k].append(np.column_stack([points[m][0] - truth for m in (*REFERENCES, "select")]))

    for s in SEEDS:
        for b in range(5):
            ids, cols = prev.draw(len(f), get_seed(name, s) + 50 + b, 10000)
            for t in PREFIX:
                score(s, t, ids, cols)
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
    choices = []
    for_paired = []
    for (t, k), arrays in all_errors.items():
        data = np.vstack(arrays)
        for idx, r in enumerate(REFERENCES):
            for_paired.append(
                dict(
                    change=name,
                    panel=panel,
                    target=t,
                    stop=k,
                    reference=r,
                    method="select",
                    **paired(data[:, [idx, -1]], len(CHANGES) * 24 * len(REFERENCES)),
                )
            )
    table = []
    for sample in (*SEEDS, "pooled"):
        streams = list(SEEDS) if sample == "pooled" else [sample]
        for t, n in PREFIX.items():
            for m in METHODS:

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
                    if m == "select":
                        terms = [(j, "ordinary") for j in (24, 36, 48)] if k == "all" else [(k, kind)]
                        num, yes, win, loss, tp, tn = sum(
                            decisions[stream, t, j, q] for stream in streams for j, q in terms
                        )
                        if num != trials:
                            raise ValueError("Incomplete decisions.")
                        choices.append(
                            {
                                "change": name,
                                "panel": panel,
                                "sample": sample,
                                "target": t,
                                "stop": k,
                                "trials": int(num),
                                "applied": int(yes),
                                "deferred": int(num - yes),
                                "applied_pct": 100 * yes / num,
                                "better_apply": int(win),
                                "better_defer": int(loss),
                                "ties": int(num - win - loss),
                                "correct_apply": int(tp),
                                "correct_defer": int(tn),
                                "accuracy_pct": 100 * (tp + tn) / max(1, win + loss),
                            }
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
    return table, proposals, for_paired, choices


def run(first, later, workers, draw=rare_draws):
    frames = [prev.prepare(a)[:2] for a in (first, later)]
    jobs = [(name, i, frame, draw) for name in CHANGES for i, frame in enumerate(matched(frames, name))]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tables = list(pool.map(replay, jobs))
    for key, parts, n in zip(
        ("external", "external_proposals", "pairs", "decisions"),
        zip(*tables, strict=True),
        (
            len(jobs) * 3 * 16 * len(METHODS),
            len(jobs) * 10,
            len(jobs) * 12 * len(REFERENCES),
            len(jobs) * 3 * 16,
        ),
        strict=True,
    ):
        rows = [row for block in parts for row in block]
        if len(rows) != n:
            raise ValueError(f"Incomplete {key}")
        write(key, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    run(first, later, args.workers, partial(rare_draws, fast=not args.portable))
