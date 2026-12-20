"""Train on 17 development configurations and independent randomized removals."""

from concurrent.futures import ProcessPoolExecutor
from functools import cache

import numpy as np
from scipy.optimize import minimize

from natural48_batch import predictions
from range48_batch import features, observed, positive
from range48_design import matched, write
from range48_external import COMMON, SIZE
from robust48_augmented import masks
from robust48_batch import ZERO, observations
from robust48_design import ESTABLISHED, KNOWN
from robust48_external import correction, parameters, terms
from robust48_pilot import FOLDS, refits
from robust48_report import read
from strata48_replay import LABELS, PREFIX, prev


def jobs(frames):
    for j, name in enumerate(ESTABLISHED):
        if name in KNOWN:
            continue
        for i, (f, x) in enumerate(matched(frames, name)):
            yield name, i, f, x, 18000, 23130000 + 10 * j + i
    for r, j, keep in masks(frames[0][0]):
        for i, (f, x) in enumerate(frames):
            yield 100 * r + j, i, f[keep], x[keep], 12000, 23140000 + 1000 * r + 10 * j + i


def pilot(job):
    name, i, f, x, n, seed = job
    ids, cols = prev.draw(len(f), seed, n)
    z = x[ids, cols]
    rows = {}
    for t, k in COMMON:
        b = prev.stops(z, t) == k
        y = f[ids[b, : PREFIX[t]]]
        w = z[b, :k]
        control = {str(j): refits()[s, c, t, k] for j, (s, c) in enumerate(FOLDS) if j}
        bank = predictions(y, w, len(f), t, k, {"zero": ZERO, **control})
        obs = observations(y, w)
        data = observed(y, w)
        zero = bank["natural_zero"][0]
        for j, key in enumerate(FOLDS):
            nat = bank["natural" + ("_" + str(j) if j else "")][0]
            p = np.clip(
                0.75 * nat + 0.25 * zero + correction(t, k, terms(nat, *obs), parameters(True)[key]), 0, 100
            )
            a = np.column_stack((p - f.mean(), *features(p, data, positive), nat - f.mean()))
            m = a.T @ a
            if not np.isfinite(m).all() or not len(a):
                raise ArithmeticError("Invalid pilot moment.")
            rows[j, t, k] = m
    return name, i, rows


@cache
def past_losses():
    return {
        (r["change"], r["panel"], r["target"])
        for r in read("diagnosis")
        if r["group"] in ("loss48", "other152")
        and r["method"] == "robust"
        and r["reference"] == "natural"
        and r["outcome"] == "loss"
    }


def collect(records, fold):
    blocks = []
    for name, i, bank in records:
        for t in PREFIX:
            parts = [(j, bank[fold, t, k]) for j, (target, k) in enumerate(COMMON) if target == t]
            total = sum(a for _, a in parts)
            count = total[1, 1]
            profile = name % 100 if isinstance(name, int) else -1
            if profile < 0:
                loss = (name, LABELS[i], t) in past_losses()
            else:
                loss = abs(total[0, 1]) > abs(total[-1, 1]) and total[0, 0] > total[-1, -1]
            blocks.append((profile, loss, count, parts))
    return blocks


def fit(records, fold, goal=0.0009, pen=0.14, ridge=0.000008, extra=True):
    blocks = collect(records, fold)
    n = len(blocks)
    length = len(COMMON) * SIZE
    profile = np.array([r[0] for r in blocks])
    actual = profile < 0
    stress = (profile >= 0) & (profile < 7)
    loss = np.array([r[1] for r in blocks]) & (actual | stress)
    subsets = [actual, loss, stress & (profile > 0), (actual | stress) & ~loss, profile >= 7]
    if extra:
        subsets.append(np.isin(profile, [7, 12]))
    h = np.stack(subsets).astype(float)
    h /= h.sum(1, keepdims=True)
    mean = np.zeros((n, length))
    lin = np.zeros((n, length))
    bias = np.zeros(n)
    mse = np.zeros(n)
    for i, (_, _, cnt, parts) in enumerate(blocks):
        for j, m in parts:
            s = slice(j * SIZE, (j + 1) * SIZE)
            mean[i, s] = m[1:-1, 1] / cnt
            lin[i, s] = m[1:-1, 0] / cnt
            bias[i] += m[0, 1] / cnt
            mse[i] += m[0, 0] / cnt
    tangent = h * 0.5 / np.sqrt(mse)
    Q = np.zeros((len(subsets), length, length))
    variance = -(mean.T @ mean) / n
    for i, (_, _, cnt, parts) in enumerate(blocks):
        for j, m in parts:
            s = slice(j * SIZE, (j + 1) * SIZE)
            g = m[1:-1, 1:-1] / cnt
            Q[:, s, s] += tangent[:, i, None, None] * g
            variance[s, s] += g / n
    P = pen * variance + ridge * np.eye(length)
    L = tangent @ lin
    bound = np.zeros(len(h) * 2)
    bound[:3] = -goal * np.array([0.15, 0.35, 1])
    # Whiten the search space and express losses in thousandths of a percentage point.
    factor = 1000.0
    A = np.linalg.cholesky(P + Q.mean(0))
    inv = np.linalg.solve(A.T, np.eye(length)) / np.sqrt(factor)
    mean = mean @ inv
    Q = inv.T @ Q @ inv
    L = L @ inv
    P = inv.T @ P @ inv

    def constraints(v):
        x = v[:-1]
        b = bias + mean @ x
        d = np.sqrt(1e-9 + b * b)
        q = Q @ x
        diff = np.r_[h @ (d - np.sqrt(1e-9 + bias**2)), (q + 2 * L) @ x]
        grad = np.vstack([h @ ((b / d)[:, None] * mean), 2 * (q + L)])
        return v[-1] + factor * (bound - diff), np.column_stack([-factor * grad, np.ones(len(diff))])

    def obj(v):
        x = v[:-1]
        return v[-1] + factor * (x @ P @ x), np.r_[2 * factor * P @ x, 1.0]

    res = minimize(
        obj,
        np.zeros(length + 1),
        jac=True,
        constraints={"type": "ineq", "fun": lambda v: constraints(v)[0], "jac": lambda v: constraints(v)[1]},
        method="SLSQP",
        options={"maxiter": 500, "ftol": 1e-11},
    )
    if not res.success or min(constraints(res.x)[0]) < -1e-7 or not np.isfinite(res.x).all():
        raise ArithmeticError((fold, res.message))
    return (inv @ res.x[:-1]).reshape(len(COMMON), SIZE)


def calibrate(job):
    fold, records = job
    return fit(records, fold)


def train(records, pool):
    tables = pool.map(calibrate, ((j, records) for j in range(len(FOLDS))))
    rows = []
    for (scheme, omitted), values in zip(FOLDS, tables, strict=True):
        for (t, k), w in zip(COMMON, values, strict=True):
            rows.append(
                dict(
                    scheme=scheme,
                    omitted=omitted,
                    target=t,
                    stop=k,
                    **{f"w{i}": round(v, 9) for i, v in enumerate(w)},
                )
            )
    write("parameters", rows)


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    frames = [prev.prepare(a)[:2] for a in (first, later)]
    with ProcessPoolExecutor(args.workers) as pool:
        train(list(pool.map(pilot, jobs(frames))), pool)
