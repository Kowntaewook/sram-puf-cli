"""Hold one development composition out of both stages of final-step selection."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from select48_design import CELLS, COHORTS
from select48_pilot import (
    LABELS,
    calibrate,
    development,
    evaluate,
    flags,
    framesets,
    parameters,
    prev,
)
from select48_study import write


def evaluate_fold(j, data, omit):
    # Each composition contributes both windows to each of the two pilots.
    n = len(LABELS) * len(COHORTS["known"])
    train, calib = data[:n], data[n:]
    keep = np.arange(n) // 2 != omit

    def subset(rows):
        return [a for i, a in enumerate(rows) if keep[i]]

    coef, choice = calibrate(subset(train), subset(calib), flags()[j, keep])
    t, k = CELLS[j]
    off, h, _, _ = parameters()[t, k]
    result = []
    for window, panel in enumerate(LABELS):
        a = np.vstack([v[2 * omit + window] for v in (train, calib)])
        err = evaluate([a], coef)[0]
        for method, value in (("never", a[:, 0]), ("margin", a[:, 1]), ("select", err)):
            result.append(
                {
                    "change": COHORTS["known"][omit],
                    "panel": panel,
                    "target": t,
                    "stop": k,
                    "method": method,
                    "trials": len(value),
                    "bias_pp": value.mean(),
                    "rmse_pp": np.sqrt(np.mean(value**2)),
                    "width_pp": 2 * h,
                    "coverage_pct": 100 * np.mean(abs(value + off) <= h),
                    "model": choice[0],
                    "pos_cut": choice[1],
                    "neg_cut": choice[2],
                }
            )
    return result


def by_target(job):
    j, data = job
    return [r for i in range(len(COHORTS["known"])) for r in evaluate_fold(j, data, i)]


def report(pool, jobs):
    rows = [r for block in pool.map(by_target, jobs) for r in block]
    write("folds", rows)


def run(path, workers, fast):
    prev.verify()
    _, first, later = prev.authentimem(path)
    frames = list(framesets(first, later, COHORTS["known"]))
    jobs = [(i, frame, stage, fast) for stage in range(2) for i, frame in enumerate(frames)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(development, jobs))
        report(pool, enumerate(zip(*rows, strict=True)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    run(args.data, args.workers, not args.portable)
