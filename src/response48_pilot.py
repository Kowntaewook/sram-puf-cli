"""Reproduce external coefficients from exploratory draws on eight known chip mixtures."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

import shift48_report as prior
from response48_external import RESIDUAL, WEIGHTS, basis
from shift48_external import FOLLOW, PREFIX, TILT, estimate, extended
from shift48_mixture import matched as frames_after
from shift48_mixture import observed
from strata48_replay import LABELS, RARE, conditional, prev


def archive():
    rows = prior.read('ablation')
    hist = {
        (r['change'], r['panel'], r['target'], r['stop'], r['method']): (r['bias_pp'], r['rmse_pp'])
        for r in rows
        if r['sample'] == 'pooled'
    }
    return np.array(
        [
            [hist[name, p, t, k, m] for name in FOLLOW for p in LABELS for t in PREFIX for k in (24, 36, 48)]
            for m in ('partial', 'tilt_free')
        ]
    )


def train(q, p, weight=0.15, reg=0.006, focus=95.0, stable=2.0):
    a, b = archive()
    losses = (abs(b) > abs(a)).all(1)
    d = q.shape[1] - 2
    means = q[:, 0, :d]
    truth = q[:, 0, -1]
    gram = q[:, :d, :d]
    pen = np.ones(d) * reg
    pen[0] = 1e-8
    pen[1] = 10 * reg
    pen[8] = 4 * reg

    def avg(v):
        return v.reshape(8, 24).mean(1)

    def expand(v):
        return np.repeat(v / 24, 24)

    A = abs(a)
    B = abs(b)
    base_rows = prior.read('ablation')
    ordinary_limit = np.mean(
        [
            r['rmse_pp']
            for r in base_rows
            if r['method'] == 'tilt_free' and r['stop'] == 'all' and r['sample'] == 'pooled'
        ]
    )

    def fn(u):
        prod = gram @ u
        bias = means @ u - truth
        mse = (prod * u).sum(1) - 2 * truth * (bias + truth) + truth**2
        rmse = np.sqrt(np.maximum(mse, 0.000001))
        ab = np.sqrt(bias**2 + 0.002**2)
        # combine conditional and ordinary designs
        wt = 0.55 + 1.35 * p
        cost = (wt * mse).sum() + weight * (bias @ bias)
        gm = wt.copy()
        gb = 2 * weight * bias
        ordinary = (p * bias).reshape(-1, 3).sum(1)
        cost += 3 * ordinary @ ordinary
        gb += 6 * p * np.repeat(ordinary, 3)
        natural = np.sqrt((p * mse).reshape(-1, 3).sum(1))
        high = max(0.0, natural.mean() - ordinary_limit + 0.003)
        cost += 90000 * high**2
        gm += 90000 * high * p * np.repeat(1 / natural, 3) / 64
        # discourage losing both metrics in a cell, protect the previous 19
        for val, limit, der in ((ab, B[:, 0], gb), (rmse, B[:, 1], gm)):
            change = np.maximum(val - limit, 0)
            factor = bias / ab if der is gb else 0.5 / rmse
            cost += stable * (change @ change)
            der += 2 * stable * change * factor
            target = np.where(losses, np.minimum(limit - 0.024, A[:, 0 if der is gb else 1] - 0.003), limit)
            over = np.maximum(val - target, 0) * losses
            cost += focus * (over @ over)
            der += 2 * focus * over * factor
            bound = np.minimum(avg(limit), avg(A[:, 0 if der is gb else 1]))
            # protect both earlier composition averages
            bound = np.maximum(bound - 0.004, 0.018)
            if der is gb:
                bound[6] = 0.080
                bound[1] = 0.162
            exceed = np.maximum(avg(val) - bound, 0)
            sw = np.array([1.0, 1.3, 1.0, 1.0, 1.0, 1.0, 1.5, 1.0]) * 3000
            cost += (sw * exceed) @ exceed
            der += 2 * expand(sw * exceed) * factor
            stop_mean = val.reshape(-1, 3).mean(0)
            stop_b = limit.reshape(-1, 3).mean(0)
            gap = np.maximum(stop_mean - stop_b + 0.0025, 0)
            cost += 50000 * gap @ gap
            der += 100000 * np.tile(gap / 64, 64) * factor
        diff = np.column_stack((ab, rmse)) - B
        joint = np.maximum(np.min(diff, axis=1) + 0.002, 0)
        active = diff[:, 0] < diff[:, 1]
        cost += 180 * (joint @ joint)
        gb += 360 * joint * active * bias / ab
        gm += 180 * joint * (~active) / rmse
        diff = np.column_stack((ab, rmse)) - A
        joint = np.maximum(np.min(diff, axis=1) + 0.007, 0)
        active = diff[:, 0] < diff[:, 1]
        cost += 300 * (joint @ joint)
        gb += 600 * joint * active * bias / ab
        gm += 300 * joint * (~active) / rmse
        grad = 2 * (gm @ (prod - truth[:, None] * means)) + gb @ means
        return cost + (pen * u) @ u, grad + 2 * pen * u

    # condition the problem using the pilot Gram matrix
    h = (gram * (0.55 + 1.35 * p)[:, None, None]).sum(0) + weight * means.T @ means + np.diag(pen)
    H = np.linalg.inv(np.linalg.cholesky(h))

    def fun(z):
        loss, grad = fn(H.T @ z)
        return loss, H @ grad

    u0 = H @ (means.T @ ((0.55 + 1.35 * p + weight) * truth))
    result = minimize(fun, u0, jac=True, method='L-BFGS-B', options={'maxiter': 400, 'ftol': 1e-12})
    return (H.T @ result.x).round(7)


def pilot(job):
    i, f, x = job
    ids, cols = prev.draw(len(f), 713100 + i, 16000)
    for t, n in PREFIX.items():
        ns = prev.stops(x[ids, cols], t)
        for k in (24, 36, 48):
            if (t, k) in RARE:
                b, c, _ = conditional(x, t, k, 7131000 + i * 10 + RARE.index((t, k)), 1600)
            else:
                b, c = ids[ns == k], cols[ns == k]
            y = f[b[:, :n]]
            z = x[b[:, :k], c[:, :k]]
            yield (i, t, k), y, z, f.mean(), (ns == k).mean()


def framesets(first, later):
    frames = [prev.prepare(y)[:2] for y in (first, later)]
    for name in FOLLOW:
        for frame, _ in frames_after(frames, np.zeros(len(first), int), name):
            yield frame


def design(y, z, t, k):
    obs, terms = observed(y, z, t, k)
    low = terms[2]
    mid = terms[4] - low
    upper = ((obs >= 6) & (obs < 9)).mean(1)
    terms = extended(terms, upper, t, k)
    baseline = estimate(terms, TILT)
    after = (y[:, k:] < 1).mean(1) if k < y.shape[1] else low
    design = basis(obs.mean(1), low, mid, upper, terms[3], (obs >= 9).mean(1), after, obs.std(1), t, k)
    return np.column_stack(np.broadcast_arrays(*design)), baseline


def moment(y, z, t, k, m):
    x, baseline = design(y, z, t, k)
    ext = np.column_stack((x, baseline, 0.0 * baseline + m))
    return ext.T @ ext / len(ext)


def sample(job):
    return [(moment(y, z, t, k, m), p) for (_, t, k), y, z, m, p in pilot(job)]


def stabilize(q, p, reg=0.02, price=10.0, protect=220000.0, aim=0.016):
    a, b = archive()
    loss = (abs(b) > abs(a)).all(1)
    win = (abs(b) < abs(a)).all(1)
    d = q.shape[1] - 2
    gram = q[:, :d, :d]
    cross = q[:, :d, -2] - q[:, :d, -1]
    start = q[:, 0, -2] - q[:, 0, -1]
    initial = q[:, -2, -2] + q[:, -1, -1] - 2 * q[:, -2, -1]
    rm = np.sqrt(initial)
    mean = gram[:, 0, :]
    frame = np.repeat(np.arange(len(FOLLOW)), 24)
    stop = np.tile([24, 36, 48], len(q) // 3)
    wt = 0.6 + 1.5 * p
    norm = (gram * wt[:, None, None]).sum(0) + mean.T @ mean + reg * np.eye(d)
    trans = np.linalg.inv(np.linalg.cholesky(norm))

    def group(mask):
        return mask / mask.sum()

    composition = np.array([group(frame == i) for i in range(len(FOLLOW))])
    groups = np.vstack((composition, group(win), *(group(stop == k) for k in (24, 36, 48))))
    margins = np.array([0.001, 0.002, 0.001, 0.001, 0.001, 0.001, 0.016, 0.001, 0.0014, 0.001, 0.001, 0.001])
    thresholds = groups @ np.column_stack((abs(start), rm)) - np.column_stack(
        (margins, np.minimum(margins, 0.002))
    )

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
        # Keep the ordinary mean bias and RMSE small.
        obs = (p * B).reshape(-1, 3).sum(1)
        ordinary = np.sqrt((p * M).reshape(-1, 3).sum(1))
        base = np.sqrt((p * initial).reshape(-1, 3).sum(1))
        cost += 4 * (obs @ obs)
        gb += 8 * p * np.repeat(obs, 3)
        over = max(0.0, ordinary.mean() - base.mean() + 0.002)
        cost += protect * over**2
        gm += protect * over * p * np.repeat(1 / ordinary, 3) / len(ordinary)
        current = np.column_stack((A, R))
        dif = current - np.column_stack((abs(start), rm))
        pos = np.maximum(dif, 0)
        cost += price * (pos**2).sum()
        grad = 2 * price * pos
        gap = np.maximum(groups @ current - thresholds, 0)
        cost += protect * (gap**2).sum()
        grad += 2 * protect * (groups.T @ gap)
        pos = np.maximum(dif + aim, 0) * loss[:, None]
        cost += 1200 * (pos**2).sum()
        grad += 2400 * pos
        for delta, scale in ((dif, 1500), (current - abs(a), 400)):
            worst = np.maximum(np.min(delta, axis=1) + 0.003, 0)
            cost += scale * (worst @ worst)
            grad[np.arange(len(q)), delta.argmin(1)] += 2 * scale * worst
        gb += grad[:, 0] * B / A
        gm += grad[:, 1] * 0.5 / R
        return cost, trans @ (2 * (gm @ (step + cross)) + gb @ mean + 2 * reg * u)

    result = minimize(fn, np.zeros(d), jac=True, method='L-BFGS-B', options={'maxiter': 1200, 'ftol': 1e-11})
    return (trans.T @ result.x).round(7)


def fit(first, later, workers, *, stable=False):
    jobs = [(i, *f) for i, f in enumerate(framesets(first, later))]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        samples = list(pool.map(sample, jobs))
    q, p = zip(*(row for part in samples for row in part), strict=True)
    return (stabilize if stable else train)(np.array(q), np.array(p))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--stable', action='store_true')
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    coeff = fit(first, later, args.workers, stable=args.stable)
    np.testing.assert_allclose(coeff, RESIDUAL if args.stable else WEIGHTS, rtol=0.0, atol=1.0e-7)
    print("Reproduced external terms", len(coeff))
