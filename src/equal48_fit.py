"""Train bounded adjustments on stream 15, including sparse draws."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import lower48_batch as b
import lower48_design as d
import lower48_vector as vector
from equal48 import STEPS, basis, prior, within48


def samples(job):
    s, _, data, sizes, _, _ = job
    f = d.Survey(data, sizes)
    run = b.stream(job, 15)
    top = np.zeros(f.N)
    top[np.argsort(-f.y, kind="stable")[: int(np.ceil(0.05 * f.N))]] = 1
    data = []
    for j, (t, n) in enumerate(b.rule.PREFIX.items()):
        eligible = np.flatnonzero(f.decisions(t) == 48)
        for block in range(8 if s == "mix57" else 2):
            rng = run.rng(6, j, 1, 48, block)
            ids = rng.choice(eligible, 5000)
            obs, (picks, col) = f.draw(ids, n, 48, rng, check=True)
            k = top[f.pilots[ids]].sum(1) + top[picks].sum(1)
            take = k <= 1 if block >= 2 else np.ones(len(ids), bool)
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
            m, left, right = bank["lower48"]
            contrasts = vector.build(f, measured[1], full, picks, col, n, se)
            summary = d.prior.extra.build(f, measured, full, picks, col, se, n)
            x = d.prior.prior.model.features(
                *measured[1], sizes, measured[0][0][0][0], f.offsets[full], n, 48
            )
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
                        summary,
                        x,
                    )
                )
            )
    return np.vstack(data).astype("f4")


def optimize(x, ids):
    _n, p, _r, _peak, _q, _matched, L, H, err, se, F, k, block = x[:13]
    guard = p >= 0.02
    core = block == 0
    rare = k <= 1
    width = np.arange(len(k)) % 16 == 0

    def table(mask):
        a = x[:, mask].astype(float)
        return np.clip(
            np.column_stack(basis(*a[:8], a[9], a[26:39], a[39:], a[14:26], np.maximum)), -2.0, 2.0
        )

    terms = []
    for sign, base in ((-1, L), (1, H)):
        floor = np.maximum(0.57 * F, 0.08) if sign < 0 else np.full_like(H, 0.06)
        for g in (False, True):
            step = STEPS[len(terms)]
            dist = (sign * err - base) / step
            mask = (guard == g) & (dist > -0.48) & (sign * err > floor)
            sel = width & (guard == g)
            factor = (
                se[sel].astype(float)
                * step
                * (80 * core[sel] / core[width].sum() + 15 * rare[sel] / rare[width].sum())
            )
            terms.append(
                (
                    table(mask),
                    dist[mask].astype(float),
                    ids[mask],
                    core[mask],
                    rare[mask],
                    table(sel),
                    factor,
                    ((floor[sel] - base[sel]) / step).astype(float),
                )
            )
    groups = []
    for take, mean, weight, gap in ((core, 0.514, 1, 0.56), (rare, 0.215, 6, 0.21)):
        den = np.bincount(ids[take], minlength=592)
        groups.append((den > 0, 100 / np.maximum(den, 1), mean, weight, gap))
    slope = 0.025
    penalty = 40.0

    def calc(flat):
        w = flat.reshape(4, -1)
        cost = 0.0
        grad = np.zeros_like(w)
        pred = []
        deriv = []
        for j, (mat, dist, labels, c, s, mwidth, amount, cut) in enumerate(terms):
            z = mat @ w[j]
            prob = expit((dist - np.clip(z, -0.30, 0.42)) / slope)
            deriv.append(-prob * (1 - prob) / slope * (z > -0.30) * (z < 0.42))
            pred.append([np.bincount(labels[u], weights=prob[u], minlength=592) for u in (c, s)])
            z = mwidth @ w[j]
            cost += np.dot(amount, np.maximum(cut, np.clip(z, -0.30, 0.42)))
            grad[j] += mwidth.T @ (amount * (z > cut) * (z > -0.30) * (z < 0.42))
        for j, (active, scale, mean, weight, gap) in enumerate(groups):
            low = (pred[0][j] + pred[1][j]) * scale
            hi = (pred[2][j] + pred[3][j]) * scale
            t = low + hi - 2 * mean
            d = low - hi
            excess = np.maximum(abs(d) - gap, 0)
            avg = t[active].mean()
            center = d[active].mean()
            cost += weight * (
                (t * t + 6 * d * d + penalty * excess**2)[active].mean() + 90 * (avg**2 + center**2)
            )
            gt = t + 90 * avg
            gd = 6 * d + penalty * excess * np.sign(d) + 90 * center
            for i, (mat, _, idx, c, s, *_) in enumerate(terms):
                gr = (gt + gd if i < 2 else gt - gd) * scale * (2 * weight / active.sum())
                grad[i] += mat.T @ (deriv[i] * (s if j else c) * gr[idx])
        reg = np.array([0.72, 0.52, 0.72, 0.52])[:, None]
        return cost + np.sum(reg * w * w), (grad + 2 * reg * w).ravel()

    res = minimize(
        calc,
        np.zeros(4 * terms[0][0].shape[1]),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 115, "maxcor": 16},
    )
    print(res.fun, res.nit, flush=True)
    w = np.round(res.x.reshape(4, -1), 4)
    return w


TARGETS = {"equal48": ((0.450, 0.184), (0.535, 0.190)), "compact": ((0.502, 0.207), (0.544, 0.204))}


def calibration(x, w):
    # Only the second block and sparse development observations are used here.
    # Loss is monotone in the additive margin offset for each of the four paths.
    n, p, _r, _peak, _q, _matched, L, H, err, _se, F, k, block = x[:13]
    guard = p >= 0.02
    core = block == 1
    rare = k <= 1
    z = np.empty((len(n), 2))
    for i in range(0, len(n), 50000):
        a = x[:, i : i + 50000].astype(float)
        mat = np.clip(np.column_stack(basis(*a[:8], a[9], a[26:39], a[39:], a[14:26], np.maximum)), -2.0, 2.0)
        both = mat @ w.T
        z[i : i + len(a[0])] = np.where((a[1] >= 0.02)[:, None], both[:, [1, 3]], both[:, [0, 2]])
    result = {name: [] for name in TARGETS}
    for j, (error, base, floor) in enumerate(((-err, L, np.maximum(0.57 * F, 0.08)), (err, H, 0.06))):
        raw = (error - base) / np.where(guard, STEPS[2 * j + 1], STEPS[2 * j])
        residual = np.where(
            (error <= floor) | (raw <= -0.30), -np.inf, np.where(raw > 0.42, np.inf, raw - z[:, j])
        )
        for name, targets in TARGETS.items():
            overall, sparse = targets[j]
            free = protected = 0.0
            for _ in range(4):
                count = round(sparse * 0.01 * rare.sum()) - np.sum(rare & ~guard & (residual > free))
                protected = threshold(residual[rare & guard], count)
                count = round(overall * 0.01 * core.sum()) - np.sum(core & guard & (residual > protected))
                free = threshold(residual[core & ~guard], count)
            result[name].extend((free, protected))
    return result


def threshold(values, losses):
    if not 0 < losses < len(values):
        raise ValueError("Infeasible development count")
    cut = len(values) - losses
    v = np.partition(values, (cut - 1, cut))
    point = 0.5 * (v[cut - 1] + v[cut])
    if not np.isfinite(point):
        raise ValueError("Calibration hit a fixed bound")
    return round(float(point), 6)


def fit(rows):
    ids = np.concatenate([v[:, 13].astype("int32") + 4 * i for i, v in enumerate(rows)])
    x = np.vstack(rows).T.copy()
    rows.clear()
    if not all((x[12] == j).sum() == 2960000 for j in (0, 1)) or (x[11] <= 1).sum() != 517746:
        raise ValueError("Expected the validated stream 15 calibration sample")
    train = (x[12] == 0) | (x[11] <= 1)
    w = optimize(x[:, train].copy(), ids[train])
    offsets = calibration(x[:, (x[12] == 1) | (x[11] <= 1)], w)
    return {"fields": list(prior.FIELDS) + within48.FIELDS, "weights": w.tolist(), "offsets": offsets}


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
