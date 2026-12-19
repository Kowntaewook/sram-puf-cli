"""Train last-stage slopes and matched controls with one or two compositions removed."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from pool48_design import CELLS, COHORTS
from pool48_external import adjustment
from pool48_study import write
from select48_pilot import (
    LABELS,
    calibrate,
    development,
    flags,
    framesets,
    prev,
)
from shrink48_batch import refits as previous
from shrink48_pilot import coefficients, design
from shrink48_pilot import fit as shrink_fit


def fit(frames, t, k):
    # Equal window weight. Penalize the mean movement within each window
    # more heavily than the draw-level movement.
    gram = np.zeros((3, 3))
    means = np.zeros_like(gram)
    cross = np.zeros(3)
    for a in frames:
        x, err = design(a, t, k)
        err = err + adjustment(t, k, a[:, 2], *a[:, 5:9].T, a[:, 10])
        mean = x.mean(0)
        gram += x.T @ x / len(a)
        means += np.outer(mean, mean)
        cross += x.T @ err / len(a)
    system = 5 * gram + 0.5 * np.diag(np.diag(gram)) + 150 * means
    return np.linalg.solve(system, -cross).round(10)


def subset(data, omit, double):
    names = COHORTS["known"]
    index = np.repeat(np.arange(len(names)), len(LABELS))
    n = len(index)
    if len(data) != 2 * n or omit not in range(len(names)):
        raise ValueError("Incomplete pilots or unknown fold.")
    keep = index != omit
    if double:
        if names[omit] == "middle20":
            raise ValueError("The double exclusion requires two different compositions.")
        keep &= index != names.index("middle20")
    return keep, [[a for i, a in enumerate(stage) if keep[i]] for stage in (data[:n], data[n:])]


def refit(j, data, cached_double=None):
    t, k = CELLS[j]
    fits = []
    for i, name in enumerate(COHORTS["known"]):
        for scheme in ("refit", "double"):
            if scheme == "double" and name == "middle20":
                continue
            keep, (a, b) = subset(data, i, scheme == "double")
            if scheme == "refit":
                old, shrink = previous()[name, t, k]
            elif cached_double is None:
                old, _ = calibrate(a, b, flags()[j, keep])
                shrink = shrink_fit(a + b, t, k)
            else:
                old, shrink = cached_double(j, i)
            fits.append(coefficients(t, k, np.r_[old, shrink, fit(a + b, t, k)], scheme=scheme, omitted=name))
    return [coefficients(t, k, fit(data, t, k))], fits


def by_cell(job):
    return refit(*job)


def save(rows):
    for key, blocks in zip(("parameters", "refits"), zip(*rows, strict=True), strict=True):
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
