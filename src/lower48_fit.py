"""Train bounded adjustments on stream 14, including sparse draws."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import lower48_vector as vector
import risk48_batch as b
import risk48_design as d
from lower48 import FIELDS, basis


def samples(job):
    s, _, data, sizes, _, _ = job
    f = d.Survey(data, sizes)
    run = b.stream(job, 14)
    top = np.zeros(f.N)
    top[np.argsort(-f.y, kind="stable")[: int(np.ceil(0.05 * f.N))]] = 1
    data = []
    for j, (t, n) in enumerate(b.rule.PREFIX.items()):
        eligible = np.flatnonzero(f.decisions(t) == 48)
        for block in range(8 if s == "mix57" else 1):
            rng = run.rng(6, j, 1, 48, block)
            ids = rng.choice(eligible, 5000)
            obs, (picks, col) = f.draw(ids, n, 48, rng, check=True)
            k = top[f.pilots[ids]].sum(1) + top[picks].sum(1)
            take = k <= 1 if block else np.ones(len(ids), bool)
            if not take.any():
                continue
            ids, picks, col, k = (v[take] for v in (ids, picks, col, k))
            full = np.column_stack((f.pilots[ids], picks[:, : n - 3]))

            def subset(v, take=take):
                if isinstance(v, (tuple, list)):
                    return tuple(subset(z) for z in v)
                return v[take] if isinstance(v, np.ndarray) and v.ndim else v

            measured = subset(obs)
            bank, info = d.predict(f, measured, full, picks, col, n, 48, False)
            _, _, use, guard, r, peak, q, se, floor, matched, _, _, p = info
            if not use.all() or not np.array_equal(guard, p.astype("f4") >= 0.02):
                raise ValueError("Inconsistent training protection")
            m, left, right = bank["risk48"]
            contrasts = vector.build(f, measured[1], full, picks, col, n, se)
            data.append(
                np.column_stack(
                    (
                        np.full(len(k), n),
                        p,
                        r,
                        peak,
                        q,
                        matched,
                        (m - left) / se,
                        (right - m) / se,
                        (f.truth - m) / se,
                        se,
                        floor / se,
                        k,
                        np.full(len(k), block),
                        np.full(len(k), j),
                        contrasts,
                    )
                )
            )
    return np.vstack(data).astype("f4")


def optimize(x, ids, reduced=False):
    n, p, offset, peak, q, matched = x[:6]
    L, H, err, se, F, k, block = x[6:13]
    guard = p >= 0.02
    core = block == 0
    sparse = k <= 1
    high = err > H
    width = np.arange(len(k)) % 12 == 0
    den = np.array([core[width].sum(), sparse[width].sum()])

    def table(mask):
        selected = [v[mask].astype(float) for v in (n, p, offset, peak, q, matched, L, H, se)]
        values = basis(*selected, x[14:, mask].astype(float), np.maximum)
        return np.clip(np.column_stack(values[:16] if reduced else values), -2.0, 2.0)

    floor = np.maximum(0.57 * F, 0.08)
    terms = []
    # Only observations near a feasible loss can have a material gradient.
    for g, step in ((False, 0.60), (True, 0.36)):
        dist = (-err - L) / step
        mask = (guard == g) & (dist > -0.61) & (-err > floor)
        use = width & (guard == g)
        factor = se[use].astype(float) * step * (55 * core[use] / den[0] + 18 * sparse[use] / den[1])
        terms.append(
            (
                table(mask),
                dist[mask].astype(float),
                ids[mask],
                core[mask],
                sparse[mask],
                table(use),
                factor,
                ((floor[use] - L[use]) / step).astype(float),
            )
        )
    groups = []
    for take, target, weight, gap in ((core, 0.495, 1, 0.72), (sparse, 0.220, 4, 0.26)):
        num = np.bincount(ids[take], minlength=592)
        scale = 100 / np.maximum(num, 1)
        h = np.bincount(ids[take & high], minlength=592) * scale
        groups.append((num > 0, scale, h, target, weight, gap))

    tail_penalty = 15.0

    def calc(w):
        w = w.reshape(2, -1)
        cost = 0
        grad = np.zeros_like(w)
        pred = []
        diff = []
        for i, (mat, dist, index, reg, rare, xw, factor, cut) in enumerate(terms):
            z = mat @ w[i]
            temp = 0.029
            pr = expit((dist - np.clip(z, -0.43, 0.6)) / temp)
            diff.append(-pr * (1 - pr) / temp * (z > -0.43) * (z < 0.6))
            pred.append([np.bincount(index[t], weights=pr[t], minlength=592) for t in (reg, rare)])
            z = xw @ w[i]
            cost += np.dot(factor, np.maximum(cut, np.clip(z, -0.43, 0.6)))
            grad[i] += xw.T @ (factor * (z > cut) * (z > -0.43) * (z < 0.6))
        for j, (active, scale, h, target, weight, gap) in enumerate(groups):
            l = (pred[0][j] + pred[1][j]) * scale
            t = l - target
            d = l - h
            over = np.maximum(0, abs(d) - gap)
            avg = t[active].mean()
            cost += weight * ((t * t + 3.0 * d * d + tail_penalty * over * over)[active].mean() + 60 * avg**2)
            delta = (
                (t + 3.0 * d + tail_penalty * np.sign(d) * over + 60 * avg)
                * scale
                * (2 * weight / active.sum())
            )
            for i, (mat, _, idx, regular, rare, *_) in enumerate(terms):
                grad[i] += mat.T @ (diff[i] * (regular if j == 0 else rare) * delta[idx])
        reg = np.array([0.26, 0.22])[:, None]
        return cost + np.sum(reg * w * w), (grad + 2 * reg * w).ravel()

    result = minimize(
        calc,
        np.zeros(2 * terms[0][0].shape[1]),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 110, "maxcor": 16},
    )
    print(result.fun, result.nit, flush=True)
    w = np.round(result.x.reshape(2, -1), 4)
    return w


def fit(rows):
    ids = np.concatenate([v[:, 13].astype("int32") + 4 * i for i, v in enumerate(rows)])
    x = np.vstack(rows).T.copy()
    rows.clear()
    if (x[12] == 0).sum() != 2960000 or (x[11] <= 1).sum() != 516446:
        raise ValueError("Expected the stream 14 development draws")
    return {"fields": FIELDS, "joint": optimize(x, ids).tolist(), "reduced": optimize(x, ids, True).tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--cache", action="store_true")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    b.verify()
    jobs, _ = b.base.source.work(args.cache, args.workers)
    dev = sorted((j for j in jobs if j[0] in ("legacy51", "mix57")), key=lambda j: (j[0], j[1] + 24 * j[-1]))
    if len(dev) != 148:
        raise ValueError("Expected 74 windows per frame")
    with ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(samples, dev))
    result = fit(rows)
    with open(args.output, "x") as f:
        json.dump(result, f, allow_nan=False, separators=(",", ":"))
        f.write("\n")


if __name__ == "__main__":
    main()
