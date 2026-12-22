"""Refit the two bounded, unprotected margin adjustments on stream 12."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import within48_batch as b
import within48_design as d
from limit48 import basis


def samples(job):
    _, _, data, sizes, _, _ = job
    f = d.Survey(data, sizes)
    run = b.stream(job, 12)
    tables = []
    for j, (target, n) in enumerate(b.rule.PREFIX.items()):
        rng = run.rng(6, j, 1, 48, 0)
        ids = rng.choice(np.flatnonzero(f.decisions(target) == 48), 5000)
        obs, (picks, col) = f.draw(ids, n, 48, rng, check=True)
        full = np.column_stack((f.pilots[ids], picks[:, : n - 3]))
        bank, info = d.prior.predict(f, obs, f.offsets[full], n, 48, False)
        _, _, _, guard, r, _, q, se, floor = info
        x = d.prior.model.features(*obs[1], sizes, obs[0][0][0][0], f.offsets[full], n, 48)
        p = 1 / (1 + np.exp(-d.prior.model.evaluate(x, *d.prior.model.packed(48, 1))))
        z = d.extra.build(f, obs, full, picks, col, se, n)
        raw = np.column_stack((x, r, p, q, z))
        features = raw.astype("f4").astype(float)
        a, c = (d.prior.model.evaluate(features, *d.packed(k)) for k in ("lower", "upper"))
        low, high = b.rule.coefficients(raw.T, a, c, guard, np.minimum, np.maximum, np.where)
        point = bank["sides48"][0]
        tables.append(
            np.column_stack([raw, a, c, low, high, (f.truth - point) / se, se, floor / se]).astype("f4")
        )
    return np.stack(tables)


def optimize(x):
    a, b, L, H, e, _se, F = x[34:]
    r, p = x[18:20]
    guard = p >= 0.02
    N = len(r)

    # Smooth tail indicators near either endpoint. Protected rows contribute
    # fixed counts at the initial development intercepts during optimization.
    def counts(mask):
        return mask.sum(1).astype(float)

    fixed, terms = [], []
    for sign, coef, scale, t in [(-1, L, a, 0.15), (1, H, b, 0.10)]:
        residual = sign * (e - r)
        floor = np.maximum(t, 0.57 * F) if sign < 0 else np.full_like(e, t)
        valid = sign * e > floor
        shift = 0.007 if sign < 0 else -0.045
        fixed.append(counts(guard & valid & (residual > coef + shift)))
        u = np.maximum(0.1, scale)
        take = valid & ~guard & (residual > coef - 0.32 * u)
        tx = x[:34, take].astype(float)
        mat = np.clip(np.stack(basis(tx, a[take], b[take]), 1), -2.0, 2.0)
        labels = np.nonzero(take)[0]
        terms.append((mat, labels, ((residual[take] - coef[take]) / u[take]).astype(float)))
    # Regularize the width on the same draws using a fixed subsample.
    z = x[:, :, :256].reshape(len(x), -1).astype(float)
    a0, b0, l0, h0, _, s0, f0 = z[34:]
    active = z[19] < 0.02
    features = np.clip(np.stack(basis(z, a0, b0), 1), -2.0, 2.0)

    def obj(w):
        w = w.reshape(2, -1)
        loss = []
        deriv = []
        for j, (mat, ids, distance) in enumerate(terms):
            adj = mat @ w[j]
            y = expit((distance - np.clip(adj, -0.16, 0.25)) / 0.025)
            loss.append((fixed[j] + np.bincount(ids, weights=y, minlength=N)) * 100 / r.shape[1])
            deriv.append(-y * (1 - y) * ((adj > -0.16) & (adj < 0.25)) / 0.025)
        l, h = loss
        gap = l - h
        miss = l + h - 1.15
        over = np.maximum(miss - 0.95, 0.0)
        big = np.maximum(abs(gap) - 0.95, 0.0)
        penalty = 60.0
        bias = gap.mean() + 0.06
        cost = np.mean(miss**2 + 3 * gap**2 + 8 * over**2 + 15 * big**2) + penalty * (
            miss.mean() ** 2 + bias**2
        )
        dx = miss + 8 * over + penalty * miss.mean()
        dy = 3 * gap + 15 * np.sign(gap) * big + penalty * bias
        grad = (
            np.array(
                [mat.T @ (deriv[j] * (dx + (1 - 2 * j) * dy)[ids]) for j, (mat, ids, _) in enumerate(terms)]
            )
            * 200
            / r.size
        )
        for j, (margin, step, minimum) in enumerate(
            ((l0 - z[18], a0, np.maximum(0.15, 0.57 * f0)), (h0 + z[18], b0, 0.10))
        ):
            delta = features @ w[j]
            u0 = np.maximum(0.1, step)
            y = margin + np.clip(delta, -0.16, 0.25) * u0
            value = np.maximum(minimum, y)
            cost += 15 * np.mean((value - np.maximum(0.25, margin)) * s0 * active)
            grad[j] += (
                15
                / len(s0)
                * (features.T @ (active * (y > minimum) * (delta > -0.16) * (delta < 0.25) * u0 * s0))
            )
        return cost + 0.55 * np.sum(w * w), (grad + 1.1 * w).ravel()

    res = minimize(
        obj,
        np.zeros(2 * terms[0][0].shape[1]),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 90, "maxcor": 16},
    )
    return np.round(res.x.reshape(2, -1), 3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    b.verify()
    jobs, _ = b.base.source.work(args.cache, args.workers)
    dev = sorted((j for j in jobs if j[0] in ("legacy51", "mix57")), key=lambda j: (j[0], j[1] + 24 * j[-1]))
    if len(dev) != 148:
        raise ValueError("Expected 74 windows per frame")
    with ProcessPoolExecutor(args.workers) as pool:
        data = np.vstack(list(pool.map(samples, dev)))
    x = data.transpose(2, 0, 1).copy()
    del data
    weights = optimize(x)
    with open(args.output, "x") as f:
        json.dump(
            {"fields": b.rule.FIELDS, "weights": weights.tolist()}, f, allow_nan=False, separators=(",", ":")
        )
        f.write("\n")


if __name__ == "__main__":
    main()
