"""Train bounded adjustments on previous assignments, including sparse draws."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import limit48_batch as b
import limit48_design as d
from risk48 import SCORE_TERMS, basis


def samples(job):
    s, _, data, sizes, _, _ = job
    f = d.Survey(data, sizes)
    run = b.stream(job, 13)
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
            stats = tuple(v[take] for v in obs[0][0][0][0])
            measured = tuple(v[take] for v in obs[1])
            full = np.column_stack((f.pilots[ids], picks[:, : n - 3]))
            x = d.prior.model.features(*measured, sizes, stats, f.offsets[full], n, 48)
            r = d.prior.model.evaluate(x, *d.prior.model.packed(48, 0))
            p = 1 / (1 + np.exp(-d.prior.model.evaluate(x, *d.prior.model.packed(48, 1))))
            q = d.prior.model.evaluate(np.column_stack([x, r, p]), *d.prior.prior.packed())
            m, B, W, P = stats
            se = np.sqrt(np.maximum(B, P) + W)
            z = d.extra.build(f, (None, measured), full, picks, col, se, n)
            raw = np.column_stack((x, r, p, q, z))
            a, c = (
                d.prior.model.evaluate(raw.astype("f4").astype(float), *d.packed(side))
                for side in ("lower", "upper")
            )
            left, right = d.baseline.coefficients(raw.T, a, c, p >= 0.02, np.minimum, np.maximum, np.where)

            def subset(v, take=take):
                if isinstance(v, (tuple, list)):
                    return tuple(subset(z) for z in v)
                return v[take] if isinstance(v, np.ndarray) and v.ndim else v

            _, info = d.prior.predict(f, subset(obs), f.offsets[full], n, 48, False)
            floor = info[8]
            l, h = d.rule.margins(
                raw.T, a, c, left, right, p >= 0.02, se, floor, np.minimum, np.maximum, np.where
            )
            data.append(
                np.column_stack(
                    (
                        raw,
                        a,
                        c,
                        l / se,
                        h / se,
                        (f.truth - m) / se,
                        se,
                        floor / se,
                        k,
                        np.full(len(k), block),
                        np.full(len(k), j),
                    )
                )
            )

    return np.vstack(data).astype("f4")


def optimize(x, ids, score_only):
    a, b, L, H, e, se, F, k, block = x[34:]
    p = x[19]
    guard = p >= 0.02
    core = block == 0
    sparse = k <= 1
    width = np.arange(len(e)) % 16 == 0
    terms = []

    def table(mask):
        z = x[:36, mask].astype(float)
        v = np.clip(np.stack(basis(z, *z[34:], np.minimum, np.maximum), axis=1), -2.0, 2.0)
        return v[:, SCORE_TERMS] if score_only else v

    for sign, base, z in [(-1, L, a), (1, H, b)]:
        for g in (False, True):
            step = np.full_like(e, 0.32 if sign < 0 else 1.1) if g else np.maximum(z, 0.1)
            floor = np.maximum(0.57 * F, 0.08) if sign < 0 else np.full_like(e, 0.06)
            dist = (sign * e - base) / step
            mask = (guard == g) & (dist > -0.41) & (sign * e > floor)
            use = width & (guard == g)
            terms.append(
                (
                    table(mask),
                    dist[mask].astype(float),
                    ids[mask],
                    core[mask],
                    sparse[mask],
                    table(use),
                    step[use].astype(float),
                    ((floor[use] - base[use]) / step[use]).astype(float),
                    se[use].astype(float),
                    sparse[use],
                    core[use],
                )
            )
    c = 592
    goals = [
        (core, 1.0, 1.14, 0.045, 3.0, 0.8, 10.0, 80.0),
        (sparse, 4.0, 0.414, 0.035, 5.0, 0.26, 18.0, 36.0),
    ]
    groups = []
    for mask, *params in goals:
        den = np.bincount(ids[mask], minlength=c)
        groups.append((den > 0, 100 / np.maximum(den, 1), *params))
    wc = np.sum(core[width])
    ws = np.sum(sparse[width])

    def calc(w):
        w = w.reshape(4, -1)
        grad = np.zeros_like(w)
        cost = 0
        pred = []
        gr = []
        for j, (mat, distance, labels, m, t, fx, step, cut, se0, sw, cw) in enumerate(terms):
            adj = mat @ w[j]
            temp = [0.018, 0.042, 0.018, 0.05][j]
            shift = np.clip(adj, -0.27, 0.36)
            pr = expit((distance - shift) / temp)
            gr.append(-pr * (1 - pr) / temp * (adj > -0.27) * (adj < 0.36))
            pred.append([np.bincount(labels[mask], weights=pr[mask], minlength=c) for mask in (m, t)])
            # Width at sampled rows, including the lower protection.
            adj = fx @ w[j]
            factor = step * se0 * (16 * cw / wc + 1.6 * sw / ws)
            cost += np.dot(factor, np.maximum(cut, np.clip(adj, -0.27, 0.36)))
            grad[j] += fx.T @ (factor * (adj > cut) * (adj > -0.27) * (adj < 0.36))
        for m0, (active, sc, weight, goal, bias, bal, threshold, pen, meanpen) in enumerate(groups):
            l = (pred[0][m0] + pred[1][m0]) * sc
            h = (pred[2][m0] + pred[3][m0]) * sc
            dif = l - h
            delta = l + h - goal
            gap = np.maximum(abs(dif) - threshold, 0.0)
            exceed = np.maximum(delta - 0.65, 0.0)
            avg = delta[active].mean()
            dev = dif[active].mean() - bias
            cost += weight * (
                np.mean((delta**2 + bal * dif**2 + pen * gap**2 + 5 * exceed**2)[active])
                + meanpen * (avg**2 + dev**2)
            )
            dt = delta + meanpen * avg + 5 * exceed
            dg = bal * dif + pen * np.sign(dif) * gap + meanpen * dev
            for j, (mat, _, labels, normal, rare, *_) in enumerate(terms):
                grad[j] += (
                    mat.T
                    @ (
                        gr[j]
                        * (normal if m0 == 0 else rare)
                        * ((dt + dg * (1 if j < 2 else -1)) * sc)[labels]
                    )
                    * (2 * weight / active.sum())
                )
        reg = np.array([0.7, 0.18, 0.7, 0.16])[:, None]
        return cost + np.sum(reg * w * w), (grad + 2 * reg * w).ravel()

    res = minimize(
        calc,
        np.zeros(4 * terms[0][0].shape[1]),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 100, "maxcor": 16},
    )
    print(res.fun, res.nit, flush=True)
    return np.round(res.x.reshape(4, -1), 4)


def fit(rows):
    ids = np.concatenate([v[:, 43].astype("int32") + 4 * i for i, v in enumerate(rows)])
    x = np.vstack([v[:, :43] for v in rows]).T.copy()
    rows.clear()
    if (x[42] == 0).sum() != 2960000 or (x[41] <= 1).sum() != 517828:
        raise ValueError("Expected the frozen stream 13 calibration sample")
    return {
        "fields": d.baseline.FIELDS,
        "joint": optimize(x, ids, False).tolist(),
        "score": optimize(x, ids, True).tolist(),
    }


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
