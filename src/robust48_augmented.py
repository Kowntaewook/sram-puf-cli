"""Calibration from new stratified deletions. No archived mixture identities are used for fitting."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import robust48_follow as follow
from natural48_batch import predictions
from robust48_batch import ZERO, observations, terms
from robust48_external import RARE
from robust48_pilot import FOLDS, SIZE, N, fit, refits
from strata48_replay import PREFIX, prev

# Disjoint removal counts relative to historical cases. Two independently resampled sizes.
# Columns are low, middle, upper, tail, random. The first seven stress endpoints.
PROFILES = (
    (0, 0, 0, 0, 3),
    (36, 0, 0, 0, 0),
    (0, 0, 0, 4, 1),
    (0, 0, 0, 1, 16),
    (18, 0, 0, 0, 0),
    (0, 0, 18, 0, 0),
    (9, 0, 9, 0, 0),
    (0, 18, 0, 0, 0),
    (13, 0, 5, 0, 0),
    (5, 0, 13, 0, 0),
    (0, 9, 9, 0, 0),
    (9, 9, 0, 0, 0),
    (0, 13, 5, 0, 0),
    (4, 10, 4, 0, 0),
    (7, 4, 7, 0, 0),
    (11, 5, 2, 0, 0),
    (2, 5, 11, 0, 0),
    (3, 12, 3, 0, 0),
    (8, 2, 8, 0, 0),
    (5, 10, 3, 0, 0),
    (6, 3, 9, 0, 0),
    (1, 9, 8, 0, 0),
    (9, 8, 1, 0, 0),
    (2, 2, 14, 0, 0),
    (14, 2, 2, 0, 0),
)


def masks(f):
    for rep in range(2):
        for j, row in enumerate(PROFILES):
            rng = np.random.default_rng(21920000 + 100 * rep + j)
            keep = np.ones(len(f), bool)
            for k, (count, mask) in enumerate(
                zip(
                    row,
                    (f < 1, (f >= 1) & (f < 3), (f >= 6) & (f < 9), f >= 9, np.ones(len(f), bool)),
                    strict=True,
                )
            ):
                n = round(count * (1.22 if rep and k != 3 else 1.0))
                keep[rng.choice(np.flatnonzero(mask & keep), n, replace=False)] = False
            yield rep, j, keep


def pilot(job):
    rep, j, i, f, x = job
    seed = 21930000 + 1000 * rep + 10 * j + i
    ids, cols = prev.draw(len(f), seed, 18000)
    z = x[ids, cols]
    rows = {}
    for t, n in PREFIX.items():
        ns = prev.stops(z, t)
        for k in (24, 36, 48):
            if (t, k) in RARE:
                continue
            b = ns == k
            y, w = f[ids[b, :n]], z[b, :k]
            obs = observations(y, w)
            controls = {str(h): refits()[s, omit, t, k] for h, (s, omit) in enumerate(FOLDS) if h}
            bank = predictions(y, w, len(f), t, k, {"zero": ZERO, **controls})
            for h in range(len(FOLDS)):
                p = bank["natural" + ("_" + str(h) if h else "")][0]
                err = p - f.mean()
                base = 0.75 * err + 0.25 * (bank["natural_zero"][0] - f.mean())
                a = np.column_stack((base, *terms(p, *obs), err))
                rows[h, t, k] = (a.T @ a / len(a), a.mean(0), float(b.mean()))
    return rep, j, i, rows


def simulated_groups(records, j):
    groups = defaultdict(list)
    for _, profile, _, rows in records:
        for t in PREFIX:
            total = np.zeros((N + 2, N + 2))
            mean = np.zeros(N + 2)
            for k in (24, 36, 48):
                if (t, k) in RARE:
                    continue
                mat, v, p = rows[j, t, k]
                idx = range(SIZE) if k == 48 else range(SIZE, 2 * SIZE)
                cols = [0, *(1 + q for q in idx), N + 1]
                m = np.zeros_like(total)
                d = np.zeros_like(mean)
                m[np.ix_(cols, cols)] = mat
                d[cols] = v
                groups[k].append((m, d))
                total += p * m
                mean += p * d
            groups["ordinary"].append((total, mean))
            if profile < 7:
                groups["matched"].append((total, mean))
            if profile in (2, 3, 5, 10, 16, 21, 23):
                groups["upper_stress"].append((total, mean))
    return {
        key: (np.stack(m), np.stack(d))
        for key, pairs in groups.items()
        for m, d in [zip(*pairs, strict=True)]
    }


# Five rare pairs have fixed offsets informed by exploratory comparisons. They do
# not use a conditional subsample as if it were an ordinary measurement.
OFFSETS = (-0.005, -0.012, -0.003, 0.003, 0.005)
PREFERENCES = {
    "ordinary": (-0.0001, -0.0001),
    "matched": (-0.0018, -0.0004),
    "upper_stress": (-0.0028, -0.001),
    24: (-0.001, -0.00055),
    36: (0.001, 0.0),
    48: (-0.0001, -0.0001),
}


def calibrate(job):
    j, groups = job
    # The follow-up group describes training scenarios, not the historical loss list.
    row = fit((j, groups), preferences=PREFERENCES, strength=0.6, focus="upper_stress")
    row["upper_stress"] = row.pop("historical")
    for i, v in enumerate(OFFSETS):
        row[f"w{2 * SIZE + i}"] = v
    return row


def training_jobs(frames):
    return [
        (r, j, i, f[keep], x[keep]) for r, j, keep in masks(frames[0][0]) for i, (f, x) in enumerate(frames)
    ]


def train(records, pool):
    tables = pool.map(calibrate, ((j, simulated_groups(records, j)) for j in range(len(FOLDS))))
    follow.write("parameters", tables)


def run(first, later, workers):
    frames = [prev.prepare(a)[:2] for a in (first, later)]
    with ProcessPoolExecutor(workers) as pool:
        records = list(pool.map(pilot, training_jobs(frames)))
        train(records, pool)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--data", type=Path, required=True)
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    run(first, later, args.workers)
