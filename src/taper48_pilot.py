"""Fit on eight historical compositions and calibrate widths with separate draws."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from response48_pilot import PREFIX, RARE, conditional, framesets, prev
from strata48_replay import LABELS
from taper48_batch import controls, design
from taper48_external import CELLS, COHORTS, ROLLBACK
from taper48_groups import labels


def tags():
    keys = [(name, p, t, k) for name in COHORTS["known"] for p in LABELS for t, k in CELLS]
    return {name: np.array([key in group for key in keys]) for name, group in labels().items()}


def fit(q, p, reg, per, trade, foc, protect, robust):
    masks = tags()
    frame = np.repeat(np.arange(8), 24)
    j = np.arange(len(q)) % 12
    d = len(q[0]) - 4
    gram = q[:, :d, :d]
    cross = q[:, :d, -1]
    mean = gram[:, 0, :]
    start = q[:, 0, -1]
    initial = q[:, -1, -1]
    tilt, partial, stable, base = [
        np.column_stack((abs(q[:, 0, i]), np.sqrt(q[:, i, i]))) for i in range(-4, 0)
    ]
    rollback = np.array([CELLS[i] in ROLLBACK for i in j])
    wt = 0.65 + 1.2 * p
    norm = (gram * wt[:, None, None] + mean[:, :, None] * mean[:, None, :]).reshape(-1, 12, d, d).sum(0)
    transforms = np.linalg.inv(np.linalg.cholesky(norm + reg * np.eye(d)))
    sets = [
        *(frame == i for i in range(8)),
        *(j % 3 == i for i in range(3)),
        *(masks[g] for g in ("prior111", "loss19", "loss13", "loss11", "loss25", "loss15", "prior75")),
    ]
    groups = np.array([a / a.sum() for a in sets])
    margins = np.array(
        [
            [0.0001, 0.0005],
            [0.0001, 0.0001],
            [0.001, 0.0005],
            [0.0002, 0.0005],
            [0.0002, 0.0005],
            [0.0001, 0.0005],
            [0.0001, 0.0001],
            [0.0003, 0.0005],
        ]
        + [[0.0006, 0.001]] * 3
        + [
            [0.0005, 0.001],
            [0.001, 0.003],
            [0.003, 0.003],
            [0.007, 0.007],
            [0.0003, 0.001],
            [0.003, 0.004],
            [0.0002, 0.001],
        ]
    )

    weights = np.array([1, 7, 4, 1, 2, 1, 7, 1, 2, 2, 2, 2, 1, 3, 1, 5, 1, 1])[:, None]
    if not robust:
        margins = np.array(
            [[0.0006, 0.001]] * 8
            + [[0.001, 0.001]] * 3
            + [
                [0.0005, 0.001],
                [0.001, 0.003],
                [0.003, 0.004],
                [0.005, 0.006],
                [0.001, 0.002],
                [0.003, 0.004],
                [0.0002, 0.001],
            ]
        )
        weights = np.array([1, 6, 3, 1, 2, 1, 6, 1, 2, 2, 2, 2, 1, 3, 1, 5, 1, 1])[:, None]
    limits = groups @ base - margins
    penalties = (
        ((base, 1300), (stable, 1100), (partial, 1100))
        if robust
        else ((base, 2800), (stable, 350), (partial, 900))
    )
    old_mean = abs((p * start).reshape(-1, 3).sum(1))
    old_rmse = np.sqrt((p * initial).reshape(-1, 3).sum(1))

    def fn(z):
        coef = np.einsum("ijk,ij->ik", transforms, z.reshape(12, d))
        u = coef[j]
        step = (gram @ u[:, :, None])[:, :, 0]
        B = start + (mean * u).sum(1)
        M = initial + ((step + 2 * cross) * u).sum(1)
        A = np.sqrt(B * B + 1e-6)
        R = np.sqrt(np.maximum(M, 1e-10))
        current = np.column_stack((A, R))
        cost = wt @ M + trade * B @ B + reg * (coef**2).sum()
        gm = wt.copy()
        gb = 2 * trade * B
        obs = (p * B).reshape(-1, 3).sum(1)
        nat = np.sqrt((p * M).reshape(-1, 3).sum(1))
        for val, limit, der, factor in (
            (abs(obs), old_mean, gb, np.sign(obs)),
            (nat, old_rmse, gm, 0.5 / nat),
        ):
            gap = np.maximum((val - limit).reshape(8, 8).mean(1) + 0.001, 0)
            cost += 1500 * (gap @ gap)
            der += 375 * p * np.repeat(np.repeat(gap, 8) * factor, 3)
        delta = current - base
        pos = np.maximum(delta, 0)
        cost += per * (pos**2).sum()
        grad = 2 * per * pos
        gap = np.maximum(groups @ current - limits, 0)
        cost += 40000 * protect * (weights * gap**2).sum()
        grad += 80000 * protect * (groups.T @ (weights * gap))
        for mask, ref, margin, penalty in (
            (masks["loss13"], stable, 0.0015 if robust else 0.002, 450 if robust else 600),
            (masks["loss11"], base, 0.004, 270),
            (masks["loss11"], partial, 0.002, 5),
            (masks["loss19"], tilt, 0.005, 1400),
            (rollback, stable, 0.0005 if robust else 0.001, 25 if robust else 40),
        ):
            gap = np.maximum(current - ref + margin, 0) * mask[:, None]
            cost += penalty * foc * (gap**2).sum()
            grad += 2 * penalty * foc * gap
        # Limit the extra dispersion at the two endpoints with frequent variance inflation.
        if robust:
            vr = M - B * B - (q[:, -2, -2] - q[:, 0, -2] ** 2)
            risk = np.maximum(vr + 0.00015, 0) * rollback
            cost += 12500 * risk @ risk
            gm += 25000 * risk
            gb -= 50000 * risk * B
        for ref, penalty in penalties:
            gap = current - ref
            both = np.maximum(gap.min(1) + 0.003, 0)
            cap = np.minimum(0.008 if robust else 0.006, both)
            cost += penalty * cap @ (2 * both - cap)
            grad[np.arange(len(q)), gap.argmin(1)] += 2 * penalty * cap
        gb += grad[:, 0] * B / A
        gm += grad[:, 1] * 0.5 / R
        raw = (2 * gm[:, None] * (step + cross) + gb[:, None] * mean).reshape(-1, 12, d).sum(
            0
        ) + 2 * reg * coef
        return cost, np.einsum("ijk,ik->ij", transforms, raw).ravel()

    result = minimize(
        fn,
        np.zeros(12 * d),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 800 if robust else 520, "ftol": 1e-11},
    )
    return np.einsum("ijk,ij->ik", transforms, result.x.reshape(12, d)).round(7)


def coefficients(q, p):
    # Combine a variance-penalized fit and the same design without the variance penalty.
    a = fit(q, p, 0.001, 140, 1, 1, 2, True)
    b = fit(q, p, 0.003, 160, 1, 0.4, 0.4, False)
    return (0.8 * (0.7 * a + 0.3 * b)).round(8)


def quantiles(matrix, u):
    error = matrix[:, -1] + matrix[:, :-4] @ u
    return np.quantile(abs(error), 0.975, method="higher")


def calibration(quant):
    # One conservative width for each stopping cell, fixed before replay.
    return np.ceil(100 * np.max(np.array(quant).reshape(-1, 12), axis=0)) / 100


def save(u, h):
    from taper48_study import write

    write(
        "parameters",
        [
            dict(target=t, stop=k, half_pp=a, **{f"w{j}": v for j, v in enumerate(row)})
            for (t, k), row, a in zip(CELLS, u, h, strict=True)
        ],
    )


def batches(i, f, x, stage):
    seed = 20400101 + 1000 * stage + 10 * i
    scale = 1 if not stage else 2
    ids, cols = prev.draw(len(f), seed, 22000 * scale)
    for t, n in PREFIX.items():
        ns = prev.stops(x[ids, cols], t)
        for k in (24, 36, 48):
            if (t, k) in RARE:
                b, c, _ = conditional(x, t, k, seed + 1 + RARE.index((t, k)), 2000 * scale)
            else:
                b, c = ids[ns == k], cols[ns == k]
            yield t, k, f[b[:, :n]], x[b[:, :k], c[:, :k]], f.mean(), (ns == k).mean()


def sample(args):
    i, f, x, weights = args
    result = []
    for j, (t, k, y, z, m, p) in enumerate(batches(i, f, x, int(weights is not None))):
        data = {name: point for name, point, _, _ in controls(y, z, len(f), t, k)}
        values = design(y, z, t, k, data["joint"], data["stable"])
        matrix = np.column_stack(
            (values, *[data[v] - m for v in ("tilt_free", "partial", "stable", "joint")])
        )
        result.append((matrix.T @ matrix / len(y), p) if weights is None else quantiles(matrix, weights[j]))
    return result


def run(path, workers):
    from taper48_external import parameters

    prev.verify()
    _, first, later = prev.authentimem(path)
    frames = list(framesets(first, later))
    with ProcessPoolExecutor(max_workers=workers) as pool:

        def draw(u):
            return [v for part in pool.map(sample, [(i, *f, u) for i, f in enumerate(frames)]) for v in part]

        q, p = zip(*draw(None), strict=True)
        u = coefficients(np.array(q), np.array(p))
        h = calibration(draw(u))
    for j, key in enumerate(CELLS):
        half, beta = parameters()[key]
        np.testing.assert_allclose(u[j], beta, rtol=0, atol=1e-7)
        np.testing.assert_equal(half, h[j])
    print("Reproduced", len(u), "fits and widths")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    run(args.data, args.workers)
