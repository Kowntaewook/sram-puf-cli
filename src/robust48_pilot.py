"""Train and delete whole compositions in both windows. No evaluation draws enter the solver."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from margin48_inverse import invert
from natural48_batch import predictions
from natural48_report import read
from pool48_batch import refits
from robust48_batch import ZERO, observations
from robust48_design import DOUBLE_NAMES, ESTABLISHED, KNOWN, schemes, write
from robust48_draw import matched
from robust48_external import RARE, SIZE, terms
from strata48_replay import LABELS, PREFIX, conditional, prev
from strata48_replay import RARE as DRAW_ORDER

FOLDS = (("full", "none"), *((s, c) for c in KNOWN for s in schemes(c)))
N = 2 * SIZE + len(RARE)
# Margins are development preferences in percentage points. They are not tests.
PREFERENCES = {
    "ordinary": (-0.0001, -0.0001),
    "matched": (-0.00245, -0.0001),
    "loss48": (-0.003, -0.00065),
    24: (-0.0003, 0.0),
    36: (0.0, 0.0),
    48: (0.0, 0.0),
}


def included(name, scheme, omitted):
    return name != omitted and not (scheme == "double" and name == "middle20")


def moments(job):
    name, i, (f, x), fast = job
    seed = 21700000 + 100 * ESTABLISHED.index(name) + 10 * i
    ids, cols = prev.draw(len(f), seed, 22000)
    z = x[ids, cols]
    folds = {j: (s, c) for j, (s, c) in enumerate(FOLDS) if included(name, s, c)}
    rows = {}
    for t, n in PREFIX.items():
        ns = prev.stops(z, t)
        for k in (24, 36, 48):
            if (t, k) in RARE:
                order = DRAW_ORDER.index((t, k))
                b, c, _ = conditional(
                    x,
                    t,
                    k,
                    seed + 1 + order,
                    1600 if name in KNOWN else 1800,
                    inverse=invert if fast else None,
                )
            else:
                b, c = ids[ns == k], cols[ns == k]
            y, w = f[b[:, :n]], x[b[:, :k], c[:, :k]]
            obs = observations(y, w)
            controls = {str(j): refits()[s, omit, t, k] for j, (s, omit) in folds.items() if j}
            bank = predictions(y, w, len(f), t, k, {"zero": ZERO, **controls})
            for j in folds:
                p = bank["natural" + ("_" + str(j) if j else "")][0]
                err = p - f.mean()
                base = 0.75 * err + 0.25 * (bank["natural_zero"][0] - f.mean())
                design = (np.ones(len(p)),) if (t, k) in RARE else terms(p, *obs)
                a = np.column_stack((base, *design, err))
                # Store only small moments. Ordinary probabilities weight the pilot objective.
                rows[j, t, k] = (a.T @ a / len(a), a.mean(0), float((ns == k).mean()))
    return name, i, rows


def build_groups(records, j, losses):
    groups = defaultdict(list)
    scheme, omitted = FOLDS[j]
    for name, i, rows in records:
        if not included(name, scheme, omitted):
            continue
        for t in PREFIX:
            total = np.zeros((N + 2, N + 2))
            mean = np.zeros(N + 2)
            for k in (24, 36, 48):
                mat, v, p = rows[j, t, k]
                if (t, k) in RARE:
                    idx = [2 * SIZE + RARE.index((t, k))]
                else:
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
            if name in DOUBLE_NAMES:
                groups["matched"].append((total, mean))
            if (name, LABELS[i], t) in losses:
                groups["loss48"].append((total, mean))
    return {
        key: (np.stack(m), np.stack(d))
        for key, pairs in groups.items()
        for m, d in [zip(*pairs, strict=True)]
    }


def fit(job, *, preferences=PREFERENCES, strength=0.12, ridge=0.000003, focus="loss48"):
    j, groups = job
    penalty = sum(groups[k][0].mean(0)[1:-1, 1:-1] for k in (24, 36, 48)) / 3
    penalty = strength * penalty + ridge * np.eye(N)

    def constraints(x):
        v = np.r_[1.0, x[:-1], 0.0]
        values = []
        gradients = []
        for key, (db, dr) in preferences.items():
            m, d = groups[key]
            b = d @ v
            mv = m @ v
            r = np.sqrt(mv @ v)
            smooth = np.sqrt(b**2 + 1e-8)
            values.extend(
                [
                    x[-1] + db - (smooth - np.sqrt(d[:, -1] ** 2 + 1e-8)).mean(),
                    x[-1] + dr - (r - np.sqrt(m[:, -1, -1])).mean(),
                ]
            )
            gradients.extend([((b / smooth)[:, None] * d).mean(0)[1:-1], (mv / r[:, None]).mean(0)[1:-1]])
        return np.array(values), np.column_stack([-np.array(gradients), np.ones(len(values))])

    def objective(x):
        a = penalty @ x[:-1]
        return x[-1] + x[:-1] @ a, np.r_[2 * a, 1.0]

    res = minimize(
        objective,
        np.zeros(N + 1),
        jac=True,
        method="SLSQP",
        constraints={"type": "ineq", "fun": lambda x: constraints(x)[0], "jac": lambda x: constraints(x)[1]},
        options={"ftol": 1e-10, "maxiter": 900},
    )
    if not res.success or min(constraints(res.x)[0]) < -1e-7:
        raise ArithmeticError((FOLDS[j], res.message))
    scheme, omitted = FOLDS[j]
    return dict(
        scheme=scheme,
        omitted=omitted,
        ordinary=len(groups["ordinary"][0]),
        historical=len(groups[focus][0]),
        **{f"w{i}": round(v, 7) for i, v in enumerate(res.x[:-1])},
    )


def run(first, later, workers, fast=True):
    frames = [prev.prepare(a)[:2] for a in (first, later)]
    losses = {
        (r["change"], r["panel"], r["target"])
        for r in read("diagnosis")
        if r["group"] == "ordinary" and r["reference"] == "guard" and r["outcome"] == "loss"
    }
    if len(losses) != 48:
        raise ValueError("The frozen loss set changed.")
    jobs = [(name, i, frame, fast) for name in ESTABLISHED for i, frame in enumerate(matched(frames, name))]
    with ProcessPoolExecutor(workers) as pool:
        records = list(pool.map(moments, jobs))
        out = list(pool.map(fit, ((j, build_groups(records, j, losses)) for j in range(len(FOLDS)))))
    write("parameters", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    run(first, later, args.workers, not args.portable)
