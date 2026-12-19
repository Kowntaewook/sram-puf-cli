"""Rebuild the selection table on the original eight pilot compositions."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import margin48_report as past
from margin48_batch import inputs
from margin48_external import parameters
from margin48_inverse import invert
from margin48_pilot import framesets
from select48_design import CELLS, COHORTS
from select48_external import parameters as decision_table
from strata48_replay import LABELS, PREFIX, RARE, conditional, prev


def development(job):
    i, (f, x), stage, fast = job
    base = 20600101 + 1000 * stage + 10 * i
    ids, cols = prev.draw(len(f), base, 28000)
    arr = []
    for t, n in PREFIX.items():
        ns = prev.stops(x[ids, cols], t)
        for k in (24, 36, 48):
            if (t, k) in RARE:
                b, c, _ = conditional(
                    x, t, k, base + 1 + RARE.index((t, k)), 2200, inverse=invert if fast else None
                )
            else:
                b, c = ids[ns == k], cols[ns == k]
            y = f[b[:, :n]]
            z = x[b[:, :k], c[:, :k]]
            mat, bank = inputs(y, z, len(f), t, k)
            point = bank["taper"][0]
            margin = np.clip(point + mat @ parameters()[t, k][3], 0, 100)
            arr.append(
                np.column_stack(
                    [
                        point - f.mean(),
                        margin - f.mean(),
                        point,
                        bank["joint"][0],
                        bank["stable"][0],
                        mat[:, 4:10],
                        mat[:, 21:24],
                        mat[:, 33:],
                    ]
                )
            )
    return arr


def features(a):
    # The first two columns store training errors. Their difference is the proposed change.
    point, joint, stable = a[:, 2:5].T
    delta = a[:, 1] - a[:, 0]
    return np.column_stack([point, point - joint, point - stable, a[:, 5:], delta])


def gate(x, delta):
    return np.column_stack([np.ones(len(x)), np.sign(delta), np.sign(delta[:, None]) * x])


def stack(cells):
    c = np.repeat(np.arange(len(cells)), [len(x) for x in cells])
    a = np.vstack(cells)
    y = a[:, 0]
    d = a[:, 1] - y
    x = features(a)
    return x, y, d, c


def moments(a):
    return np.column_stack([[v.mean() for v in a], [np.sqrt(v @ v / len(v)) for v in a]])


def fit(cells, ratio, protect, reg, focus, adv):
    x, y, d, c = stack(cells)
    n = len(cells)
    count = np.bincount(c)
    m, s = x.mean(0), x.std(0)
    s[s < 1e-8] = 1.0
    z = gate((x - m) / s, d)

    def mean(v):
        return np.bincount(c, weights=v) / count

    g = d * (2 * y + d)
    b0 = mean(y)
    r0 = np.sqrt(mean(y * y))
    b1 = mean(y + d)
    r1 = np.sqrt(mean((y + d) ** 2))
    w = 1 + focus * adv

    def loss(beta):
        p = expit(z @ beta)
        B = b0 + mean(p * d)
        R = np.sqrt(r0 * r0 + mean(p * g))
        A = np.sqrt(B * B + 1e-6)
        cost = w @ (ratio * A + R)
        ga = w * ratio
        gr = w.copy()
        for refB, refR, factor in ((b1, r1, 1.0), (b0, r0, 0.5)):
            erra = A - abs(refB)
            errr = R - refR
            aa, rr = np.maximum(erra, 0), np.maximum(errr, 0)
            cost += protect * factor * (aa @ aa + rr @ rr)
            ga = ga + 2 * protect * factor * aa
            gr = gr + 2 * protect * factor * rr
        grad = (ga * B / A / count)[c] * d + (gr * 0.5 / R / count)[c] * g
        return cost / n + reg * (beta @ beta), z.T @ (grad * p * (1 - p)) / n + 2 * reg * beta

    res = minimize(
        loss, np.zeros(z.shape[1]), jac=True, method="L-BFGS-B", options={"maxiter": 80, "ftol": 1e-10}
    )
    v = res.x
    return np.r_[v[0], v[1] - m @ (v[2:] / s), v[2:] / s]


def evaluate(a, b):
    x, _y, d, c = stack(a)
    apply = gate(x, d) @ b > 0
    return [
        np.where(mask[:, None], v[:, 1:2], v[:, 0:1]).ravel()
        for v, mask in zip(a, np.split(apply, np.flatnonzero(np.diff(c)) + 1), strict=True)
    ]


def proposals(train, calib, betas):
    # Sweep decision thresholds on two pilot batches. Zero is the soft model cutoff.
    # Thresholds may differ by sign because the distribution of d is asymmetric.
    x0, y0, d0, c0 = stack(train)
    x1, y1, d1, c1 = stack(calib)
    z = [gate(x0, d0), gate(x1, d1)]
    n = len(train)

    def risks(y, d, c, s, grid):
        m = len(grid)
        count = np.bincount(c)
        obs = np.bincount(c, weights=y) / count
        mse = np.bincount(c, weights=y * y) / count
        # Index 0 corresponds to a score below the first threshold.
        h = np.searchsorted(grid, s)

        def total(v, positive):
            ix = c * (m + 1) + h
            u = np.bincount(ix, weights=v * positive, minlength=n * (m + 1)).reshape(n, m + 1)
            return np.cumsum(u[:, ::-1], axis=1)[:, ::-1][:, 1:] / count[:, None]

        def changes(v):
            return total(v, d >= 0)[:, :, None] + total(v, d < 0)[:, None, :]

        bias = obs[:, None, None] + changes(d)
        rmse = np.sqrt(mse[:, None, None] + changes(d * (2 * y + d)))
        return np.stack((abs(bias), rmse))

    arr = []
    for beta in betas:
        a, b = [g @ beta for g in z]
        scale = max(a.std(), 0.01)
        grid = np.linspace(-2, 2, 33) * scale
        risk = np.stack([risks(y0, d0, c0, a, grid), risks(y1, d1, c1, b, grid)])
        arr.append((risk, grid))
    return arr


def choose(train, calib, betas, options, params, flag):
    ratio, penalty, conserve, prior = params
    original = np.array(
        [[abs(moments([r[:, col] for r in data])).T for data in (train, calib)] for col in (0, 1)]
    )
    base, ref = original[:, :, :, :, None, None]
    best = np.inf
    for i, (risk, grid) in enumerate(options):
        a, r = (risk - ref).transpose(1, 0, 2, 3, 4)
        cost = (ratio * a + r).mean((0, 1))
        cost += conserve * (np.maximum(a.mean(1), 0).max(0) + np.maximum(r.mean(1), 0).max(0))
        for control, w in ((base, 0.5), (ref, 1)):
            delta = risk - control
            cost += penalty * w * (np.maximum(delta, 0) ** 2).mean((0, 1, 2))
            cost += prior * w * np.maximum(delta.min(1) + 0.0003, 0).mean((0, 1))
        if flag.any():
            means = np.stack((a[:, flag].mean(1), r[:, flag].mean(1)))
            cost += 3 * np.maximum(means + 0.0005, 0).max((0, 1))
            cost += 0.18 * means.mean((0, 1))
        cost += 0.25 * np.maximum(a + r, 0).mean((0, 1))
        # extra weight on agreement between the pilots
        cost += 0.3 * abs((a + r).mean(1)[0] - (a + r).mean(1)[1])
        j, k = np.unravel_index(cost.argmin(), cost.shape)
        if cost[j, k] < best:
            best = cost[j, k]
            result = betas[i].copy()
            result[0] -= (grid[j] + grid[k]) / 2
            result[1] -= (grid[j] - grid[k]) / 2
            choice = (i, j, k)
    return result, choice


@cache
def flags():
    bank = past.history.prior.external_cells(past.read("external"))
    return np.array(
        [
            [
                bool(past.counts([bank[name, p, t, k]], "margin", "taper")[1])
                for name in COHORTS["known"]
                for p in LABELS
            ]
            for t, k in CELLS
        ]
    )


SPECS = [
    (0.8, 50, 0.00003, 0.5),
    (1.6, 150, 0.00002, 2),
    (1, 300, 0.00001, 1),
    (1.35, 120, 0.00001, 0.25),
    (2.0, 120, 0.00002, 0.5),
    (1.55, 650, 0.00002, 4),
]


def calibrate(train, calib, flag):
    bs = [fit(train, *par, flag) for par in SPECS]
    opts = proposals(train, calib, bs)
    coef, index = choose(train, calib, bs, opts, (1.7, 110, 2, 3), flag)
    return coef.round(10), index


def verify(path, workers, fast):
    prev.verify()
    _, first, later = prev.authentimem(path)
    frames = list(framesets(first, later, COHORTS["known"]))
    jobs = [(i, frame, stage, fast) for stage in range(2) for i, frame in enumerate(frames)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(development, jobs))
    for j, cell in enumerate(CELLS):
        first, second = [row[j] for row in rows[:16]], [row[j] for row in rows[16:]]
        coef, index = calibrate(first, second, flags()[j])
        np.testing.assert_allclose(coef, decision_table()[cell], atol=1e-8, rtol=0)
        print(cell, index, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    verify(args.data, args.workers, not args.portable)
