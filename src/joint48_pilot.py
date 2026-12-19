"""Fit an external adjustment from the eight original composition pilots and frozen loss groups."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from joint48_external import CELLS, CUTS, WEIGHTS, features
from response48_external import RESIDUAL
from response48_mixture import extra as controls
from response48_pilot import FOLLOW, LABELS, design, framesets, pilot, prev
from shift48_mixture import observed


def matrix(y, z, t, k, stable, tilt):
    obs, terms = observed(y, z, t, k)
    low = terms[2]
    after = (y[:, k:] < 1).mean(1) if k < y.shape[1] else low
    raw = features(
        obs.mean(1),
        low,
        terms[4] - low,
        ((obs >= 6) & (obs < 9)).mean(1),
        terms[3],
        (obs >= 9).mean(1),
        after,
        obs.std(1),
        obs[:, 24:].mean(1) if obs.shape[1] > 24 else obs.mean(1),
        [(obs < b).mean(1) for b in CUTS],
        t,
        k,
        stable,
        tilt,
    )
    return np.column_stack(np.broadcast_arrays(*raw))


def moment(y, z, t, k, m, total):
    design0, tilt = design(y, z, t, k)
    stable = tilt + design0 @ RESIDUAL
    x = matrix(y, z, t, k, stable, tilt)
    partial = next(controls(y, z, total, t, k))[1]
    ext = np.column_stack((x, tilt - m, partial - m, stable - m))
    return ext.T @ ext / len(ext)


from scipy.optimize import minimize

import response48_report as prior


def masks():
    tags = prior.historical_groups()
    bank = prior.external_cells(prior.read("stable"))
    ids = [(name, p, t, k) for name in FOLLOW for p in LABELS for t, k in CELLS]
    loss = np.array([prior.counts([bank[key]], "stable", "tilt_free")[1] for key in ids], bool)
    partial = np.array([prior.counts([bank[key]], "stable", "partial")[1] for key in ids], bool)
    old = np.array([tags[key] == "loss19" for key in ids])
    wins = np.array([tags[key] == "prior111" for key in ids])
    return loss, partial & old, old, wins


def train(q, p, reg=0.005, pol=0.8, joint=3.0, margin=0.008):
    l25, l15, old, wins = masks()
    d = q.shape[1] - 3
    gram = q[:, :d, :d]
    mean = q[:, 0, :d]
    cross = q[:, :d, -1]
    start = q[:, 0, -1]
    initial = q[:, -1, -1]
    controls = [np.column_stack((abs(q[:, 0, j]), np.sqrt(q[:, j, j]))) for j in (-1, -3, -2)]
    base, tilt, partial = controls
    frame = np.repeat(np.arange(8), 24)
    stop = np.tile([24, 36, 48], len(q) // 3)
    wt = 0.5 + 1.5 * p
    norm = (gram * wt[:, None, None]).sum(0) + mean.T @ mean + reg * np.eye(d)
    trans = np.linalg.inv(np.linalg.cholesky(norm))

    def group(mask):
        return mask / mask.sum()

    groups = np.array(
        [
            *(group(frame == i) for i in range(8)),
            group(wins),
            group(old),
            *(group(stop == k) for k in (24, 36, 48)),
            group(l25),
            group(l15),
        ]
    )
    limits = (
        groups @ base
        - np.array(
            [
                0.001,
                0.005,
                0.000,
                0.001,
                0.001,
                0.001,
                0.006,
                0.001,
                0.001,
                0.006,
                0.002,
                0.002,
                0.002,
                0.007,
                0.014,
            ]
        )[:, None]
    )
    limits[1, 1] = groups[1] @ base[:, 1] - 0.003
    limits[6, 1] = groups[6] @ base[:, 1] - 0.002
    ordinary = np.sqrt((p * initial).reshape(-1, 3).sum(1))
    initial_b = abs((p * start).reshape(-1, 3).sum(1))

    def fn(z):
        u = trans.T @ z
        step = gram @ u
        B = start + mean @ u
        M = initial + ((step + 2 * cross) * u).sum(1)
        R = np.sqrt(np.maximum(M, 1e-9))
        A = np.sqrt(B * B + 1e-6)
        cost = wt @ M + 0.4 * (B @ B) + reg * (u @ u)
        gm = wt.copy()
        gb = 0.8 * B
        obs = (p * B).reshape(-1, 3).sum(1)
        natural = np.sqrt((p * M).reshape(-1, 3).sum(1))
        over = max(0.0, natural.mean() - ordinary.mean() + 0.004)
        bias = max(0.0, abs(obs).mean() - initial_b.mean() + 0.002)
        cost += 80000 * (over**2 + bias**2)
        gm += 80000 * over * p * np.repeat(1 / natural, 3) / len(natural)
        gb += 160000 * bias * p * np.repeat(np.sign(obs), 3) / len(obs)
        current = np.column_stack((A, R))
        dif = current - base
        pos = np.maximum(dif, 0)
        cost += 10 * (pos**2).sum()
        grad = 20 * pos
        gap = np.maximum(groups @ current - limits, 0)
        protect = 80000 * pol * np.array([1, 1.75, 1, 1, 1, 1, 1.75, 1, 2, 1, 1, 1, 1, 1, 1])[:, None]
        cost += (protect * gap**2).sum()
        grad += 2 * (groups.T @ (protect * gap))
        for mask, ref, tgt, factor in (
            (l25, base, margin, 900),
            (l15, base, margin, 900),
            (l25, tilt, 0.003, 5),
            (old, tilt, 0.005, 80),
            (l15, partial, 0.002, 1),
        ):
            pos = np.maximum(current - ref + tgt, 0) * mask[:, None]
            cost += factor * (pos**2).sum()
            grad += 2 * factor * pos
        # Minimize variation at target 0.5 while protecting the low and upper removals.
        V0 = initial - start**2
        change = M - B**2 - V0
        large = np.tile([1.0, 1.0, 1.0] + [0.0] * 9, 16)
        risk = np.maximum(change + 0.002, 0) * large
        cost += 20000.0 * risk @ risk
        gm += 40000.0 * risk
        gb -= 80000.0 * risk * B
        for ref, scale, buffer in ((base, 1900, 0.003), (tilt, 600, 0.004), (partial, 700, 0.006)):
            delta = current - ref
            worst = np.maximum(np.min(delta, axis=1) + buffer, 0)
            cap = np.minimum(worst, 0.006)
            cost += joint * scale * (cap @ (2 * worst - cap))
            grad[np.arange(len(q)), delta.argmin(1)] += 2 * joint * scale * cap
        gb += grad[:, 0] * B / A
        gm += grad[:, 1] * 0.5 / R
        return cost, trans @ (2 * (gm @ (step + cross)) + gb @ mean + 2 * reg * u)

    result = minimize(fn, np.zeros(d), jac=True, method='L-BFGS-B', options={'maxiter': 450, 'ftol': 1e-10})
    return (trans.T @ result.x).round(7)


def sample(job):
    return [(moment(y, z, t, k, m, len(job[1])), p) for (_, t, k), y, z, m, p in pilot(job)]


def fit(first, later, workers):
    jobs = [(i, *f) for i, f in enumerate(framesets(first, later))]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        samples = list(pool.map(sample, jobs))
    q, p = zip(*(row for part in samples for row in part), strict=True)
    return train(np.array(q), np.array(p))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    coeff = fit(first, later, args.workers)
    np.testing.assert_allclose(coeff, WEIGHTS, rtol=0.0, atol=1e-7)
    print('Reproduced external terms', len(coeff))
