"""Reconstruct the development trees and four calibration vectors from stream 11."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from sklearn.ensemble import HistGradientBoostingRegressor

import sides48_batch as prior
import sides48_design as design
from recover48_fit import portable
from within48 import FIELDS, PREFIX, terms
from within48_features import build


def samples(job):
    source, _, data, sizes, _, _ = job
    f = design.Survey(data, sizes)
    run = prior.stream(job, 11)
    top = np.zeros(f.N)
    top[np.argsort(-f.y, kind="stable")[: int(np.ceil(0.05 * f.N))]] = 1
    core, additional = [], []
    for j, (target, n) in enumerate(PREFIX.items()):
        available = np.flatnonzero(f.decisions(target) == 48)
        for block in range(5 if source == "mix57" else 1):
            rng = run.rng(6, j, 1, 48, block)
            ids = rng.choice(available, 5000)
            obs, (picks, col) = f.draw(ids, n, 48, rng, check=True)
            k = top[f.pilots[ids]].sum(1) + top[picks].sum(1)
            # Only the training sample filter and labels may use complete scores.
            if block:
                mask = k <= 1
                ids, picks, col, k = (v[mask] for v in (ids, picks, col, k))
                stats = tuple(v[mask] for v in obs[0][0][0][0])
                measured = tuple(v[mask] for v in obs[1])
            else:
                stats = obs[0][0][0][0]
                measured = obs[1]
            full = np.column_stack((f.pilots[ids], picks[:, : n - 3]))
            x = design.model.features(*measured, sizes, stats, f.offsets[full], n, 48)
            r = design.model.evaluate(x, *design.model.packed(48, 0))
            score = 1 / (1 + np.exp(-design.model.evaluate(x, *design.model.packed(48, 1))))
            q = design.model.evaluate(np.column_stack((x, r, score)), *design.prior.packed())
            m, B, W, P = stats
            se = np.sqrt(np.maximum(B, P) + W)
            z = build(f, (None, measured), full, picks, col, se, n)
            rows = np.column_stack((x, r, score, q, z, (f.truth - m) / se, k))
            if block:
                additional.append(np.column_stack([rows, np.full(len(ids), j)]))
            else:
                core.append(rows.astype("f4"))
    return np.stack(core), np.vstack(additional) if additional else None


def fit(jobs):
    table = np.concatenate([rows for rows, _ in jobs])
    extra = np.vstack(
        [np.column_stack([v[:, :-1], v[:, -1] + i * 4]) for i, (_, v) in enumerate(jobs[len(jobs) // 2 :])]
    )
    training = table[:, :1200, :].reshape(-1, 36)
    features = np.ascontiguousarray(training[:, :34])
    result = {"fields": FIELDS}
    predicted = []
    sparse = []
    for side, sign in [("lower", -1), ("upper", 1)]:
        y = sign * (training[:, 34] - training[:, 18])
        reg = HistGradientBoostingRegressor(
            loss="quantile",
            quantile=0.98,
            max_iter=90,
            max_leaf_nodes=16,
            learning_rate=0.12,
            l2_regularization=1,
            early_stopping=False,
            random_state=75,
        )
        reg.fit(features, y)
        result[side] = portable(reg)
        predicted.append(np.stack([reg.predict(arr[:, :34]) for arr in table]))
        sparse.append(reg.predict(extra[:, :34].astype("f4")))
    print(
        "Quantile training rows",
        len(training),
        "calibration assignments",
        table.shape[0] * table.shape[1],
        "additional sparse rows",
        len(extra),
        flush=True,
    )
    combined = np.column_stack((extra[:, :36], *sparse, extra[:, -1])).T
    result["weights"] = optimize(table.transpose(2, 0, 1), *predicted, combined).tolist()
    return result


def optimize(x, a, b, extra):
    # Tail targets and penalties are expressed in percentage points.
    opts = (1.17, 4.0, 1.5, 0.45, 3.0, 0.2, 0.04)
    c = len(x[0])
    labels = np.broadcast_to(np.arange(c)[:, None], a.shape)
    count = np.bincount(labels.ravel())
    sparse = x[35] <= 1
    denom = np.bincount(labels[sparse], minlength=c)
    prot = x[19] >= 0.02
    e = x[34]
    r = x[18]
    # Additional sparse draws contribute only to the second objective.
    mapped = extra[-1].astype(int) + c // 2
    denom = denom + np.bincount(mapped, minlength=c)
    # Keep only rows potentially near a margin to avoid a large dense feature matrix.
    v = []
    for sign, scale in [(-1, a), (1, b)]:
        for g in [False, True]:
            residual = sign * (e - r)
            take = (
                (prot == g)
                & (e * sign > 0.25)
                & (residual > (0.68 * scale if not g else (0.01 if sign == -1 else 0.85)))
            )
            tx = x[:, take].astype(float)
            ex = extra[:36]
            ea, eb = extra[36:38]
            er = sign * (ex[34] - ex[18])
            sub = (
                ((ex[19] >= 0.02) == g)
                & (ex[34] * sign > 0.25)
                & (er > (0.68 * (ea if sign < 0 else eb) if not g else (0.01 if sign == -1 else 0.85)))
            )
            tx = np.column_stack([tx, ex[:, sub]])
            ti = np.r_[labels[take], mapped[sub]]
            ts = np.r_[sparse[take], np.ones(sub.sum(), bool)]
            uu = np.r_[residual[take].astype(float), er[sub]]
            aa = np.r_[a[take], ea[sub]]
            bb = np.r_[b[take], eb[sub]]
            zz = aa if sign == -1 else bb
            t = np.clip(np.stack(terms(tx, aa, bb), 1), -2, 2).astype("f8")
            if g:
                base, lo, hi, temp = (
                    (0.65 * zz, -0.27, 0.50, 0.04)
                    if sign == -1
                    else (3.4 - 3 * np.maximum(tx[10] - 0.1, 0), 1.15, 4.2, 0.09)
                )
                step = np.ones_like(base)
            else:
                base = 1.15 * zz
                step = zz
                lo, hi, temp = -0.29, 0.6, 0.045
            v.append((t, base.astype(float), step.astype(float), lo, hi, temp, ti, ts, uu, take.sum()))

    # Four rows correspond to lower and upper, each unprotected then protected.
    def obj(w):
        w = w.reshape(4, -1)
        pred, grads = [], []
        for j, (t, base, step, lo, hi, temp, ids, s, res, orig) in enumerate(v):
            shift = t @ w[j]
            if j == 3:
                shift += base
            z = np.clip(shift, lo, hi)
            m = base + z * step if j < 3 else z
            d = step * ((shift > lo) & (shift < hi))
            if j == 1:
                d *= m > 0.08
                m = np.maximum(m, 0.08)
            heat = temp * step
            miss = expit((res - m) / heat)
            grads.append(-miss * (1 - miss) * d / heat)
            pred.append(
                (
                    np.bincount(ids[:orig], weights=miss[:orig], minlength=c),
                    np.bincount(ids[s], weights=miss[s], minlength=c),
                )
            )
        # Penalize both the equal-cell loss and departures of its means from the targets.
        cost = 0
        grad = np.zeros_like(w)
        for k, (den, weight, target, bal) in enumerate(
            ((count, 1, opts[0], opts[1]), (denom, opts[2], opts[3], opts[4]))
        ):
            idx = den > 0
            sc = 100 / np.maximum(den, 1)
            low = (pred[0][k] + pred[1][k]) * sc
            high = (pred[2][k] + pred[3][k]) * sc
            diff = low - high
            y = (low + high) - target
            excess = np.maximum(0, y - 0.9)
            meanpen = 15 if k else 6
            gapgoal = opts[6] if not k else 0.0
            dg = diff[idx].mean() - gapgoal
            cost += weight * meanpen * (y[idx].mean() ** 2 + dg**2)
            cost += weight * np.mean((y * y + bal * diff * diff + 3 * excess**2)[idx])
            for j, (t, _, _, _, _, _, ids, s, _, orig) in enumerate(v):
                dx = (
                    weight
                    * 2
                    * (
                        y
                        + 3 * excess
                        + meanpen * y[idx].mean()
                        + (bal * diff + meanpen * dg) * (1 if j < 2 else -1)
                    )
                    * sc
                    / idx.sum()
                )
                grad[j] += t.T @ (dx[ids] * grads[j] * (s if k else (np.arange(len(ids)) < orig)))
        reg = np.array([opts[5], 0.35, opts[5], 0.035])[:, None]
        return cost + np.sum(reg * w * w), (grad + 2 * reg * w).ravel()

    result = minimize(
        obj,
        np.zeros(v[0][0].shape[1] * 4),
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": 90, "maxcor": 16},
    )
    print("fit", result.nit, result.fun, flush=True)
    return np.round(result.x.reshape(4, -1), 3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--cache", action="store_true")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    prior.verify()
    jobs, _ = prior.base.source.work(args.cache, args.workers)
    dev = sorted(
        [j for j in jobs if j[0] in ("legacy51", "mix57") and (not j[-1] or j[1] % 2 == 0)],
        key=lambda j: (j[0], j[1] + 24 * j[-1]),
    )
    if len(dev) != 98:
        raise ValueError("Expected 49 development windows per frame")
    with ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(samples, dev))
    result = fit(rows)
    with open(args.output, "x") as f:
        json.dump(result, f, allow_nan=False, separators=(",", ":"))
        f.write("\n")


if __name__ == "__main__":
    main()
