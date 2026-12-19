"""Fit three slopes from the two previous pilots and replay both exclusion procedures."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from select48_pilot import (
    LABELS,
    calibrate,
    development,
    evaluate,
    flags,
    framesets,
    prev,
)
from shrink48_design import CELLS, COHORTS
from shrink48_external import anchor, prior
from shrink48_study import write


def design(a, t, k):
    taper, joint, stable = a[:, 2:5].T
    d = a[:, 1] - a[:, 0]
    base = anchor(t, k, taper, taper + d, joint, stable, a[:, 6] + 0.3, a[:, 7] + 0.2)
    return np.column_stack([taper - joint, taper - stable, d]), a[:, 0] + (base - taper)


def fit(frames, t, k):
    # Equal window weight. Penalize the mean movement within each window
    # more heavily than the draw-level movement.
    gram = np.zeros((3, 3))
    means = np.zeros_like(gram)
    cross = np.zeros(3)
    for a in frames:
        x, err = design(a, t, k)
        mean = x.mean(0)
        gram += x.T @ x / len(a)
        means += np.outer(mean, mean)
        cross += x.T @ err / len(a)
    system = 4 * gram + 0.5 * np.diag(np.diag(gram)) + 100 * means
    return np.linalg.solve(system, -cross).round(10)


def coefficients(t, k, beta, **keys):
    return dict(**keys, target=t, stop=k, **{f"w{i}": v for i, v in enumerate(beta)})


def subset(data, omit):
    # Remove both windows from each pilot before computing any fit moments.
    n = len(COHORTS["known"]) * len(LABELS)
    if len(data) != 2 * n:
        raise ValueError("Expected two complete pilots.")
    keep = np.arange(n) // len(LABELS) != omit
    return keep, [[a for i, a in enumerate(stage) if keep[i]] for stage in (data[:n], data[n:])]


def refit(j, data, old_fit=None):
    t, k = CELLS[j]
    n = len(COHORTS["known"]) * len(LABELS)
    full = fit(data, t, k)
    fits = []
    folds = []
    off, h, _, _ = prior.parameters()[t, k]
    for omit, name in enumerate(COHORTS["known"]):
        keep, (first, second) = subset(data, omit)
        old, choice = calibrate(first, second, flags()[j, keep]) if old_fit is None else old_fit(j, omit)
        new = fit(first + second, t, k)
        fits.append(
            coefficients(
                t, k, np.r_[old, new], omitted=name, model=choice[0], pos_cut=choice[1], neg_cut=choice[2]
            )
        )
        for window, panel in enumerate(LABELS):
            i = 2 * omit + window
            a = np.vstack([data[i], data[n + i]])
            x, base = design(a, t, k)
            truth = a[:, 2] - a[:, 0]
            err = evaluate([a], old)[0]
            for method, value in (
                # As in select48, never retains the margin interval around the taper point.
                ("never", a[:, 0]),
                ("margin", a[:, 1]),
                ("select_refit", err),
                ("anchor", base),
                ("shrink_refit", base + x @ new),
            ):
                error = np.clip(value + truth, 0, 100) - truth
                hits = int((abs(error + off) <= h).sum())
                folds.append(
                    {
                        "change": name,
                        "panel": panel,
                        "target": t,
                        "stop": k,
                        "method": method,
                        "trials": len(a),
                        "hits": hits,
                        "bias_pp": error.mean(),
                        "rmse_pp": np.sqrt(np.mean(error**2)),
                        "width_pp": 2 * h,
                        "coverage_pct": 100 * hits / len(a),
                    }
                )
    return [coefficients(t, k, full)], fits, folds


def by_cell(job):
    return refit(*job)


def save(rows):
    for key, blocks in zip(("parameters", "refits", "folds"), zip(*rows, strict=True), strict=True):
        write(key, [r for block in blocks for r in block])


def run(path, workers, fast):
    prev.verify()
    _, first, later = prev.authentimem(path)
    frames = list(framesets(first, later, COHORTS["known"]))
    jobs = [(i, frame, stage, fast) for stage in range(2) for i, frame in enumerate(frames)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        data = list(pool.map(development, jobs))
        save(pool.map(by_cell, enumerate(zip(*data, strict=True))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    run(args.data, args.workers, not args.portable)
