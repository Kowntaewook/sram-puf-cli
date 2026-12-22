"""Rebuild the development calibration used to choose the frozen two-sided weights."""

import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import sides48 as rule
import sides48_batch as batch
from sides48_design import Survey, model, predict


def examples(job):
    _, _, data, sizes, _, _ = job
    f = Survey(data, sizes)
    run = batch.previous.stream(job, 10)
    cells = []
    for j, (target, n) in enumerate(rule.PREFIX.items()):
        rng = run.rng(6, j, 1, 48, 0)
        ids = rng.choice(np.flatnonzero(f.decisions(target) == 48), 5000)
        obs, (picks, _) = f.draw(ids, n, 48, rng, check=True)
        # Preserve the simulator's 5000-row RNG ordering before taking the first 1000.
        full = np.column_stack((f.pilots[ids], picks[:, : n - 3]))
        offsets = f.offsets[full]
        bank, info = predict(f, obs, offsets, n, 48, False)
        point, lo, hi = bank["tailfit48"]
        _, _, use, _, r, _, q, se, floor = info
        if not use.all():
            raise ValueError("Expected active 48-board model")
        x = model.features(*obs[1], sizes, obs[0][0][0][0], offsets, n, 48)
        score = 1 / (1 + np.exp(-model.evaluate(x, *model.packed(48, 1))))
        cols = (f.truth - point, point - lo, hi - point, floor, se, r, q, score, x)
        cells.append(np.column_stack(cols)[:1000].astype("f4"))
    return np.stack(cells)


def fit(rows):
    # Retain single precision through the development feature construction.
    e, left, right, floor, se, r, q, p, *inputs = np.concatenate(rows).transpose(2, 0, 1).copy()
    x = dict(zip(model.rule.FIELDS, inputs, strict=True))
    raw = rule.basis(x, r, q, np.minimum, np.maximum)
    basis = np.stack((np.ones_like(r), *raw[1:], np.clip(r, 0, 2)), axis=-1)
    features = basis.reshape(r.size, -1).astype("f8")

    def flat(a):
        return a.astype("f8").ravel()

    scale = flat(se)
    prediction = flat(r)
    residual = flat(e / se - r)
    protected = flat(p >= 0.02)
    old_width = flat(right + left)
    weak = x["peak"] < 0.20
    lower = flat(np.where(weak, 0.75, 0.50))
    upper = flat(np.minimum(3.4, 1.32 * q + np.clip(q - 0.8, 0, 0.6)))
    protected_upper = flat(np.where(weak, 3.25, np.minimum(3.4, 1.2 + 1.3 * q)))
    # The smooth training surrogate used 80% of the floor. The locked
    # deployment rule applies 75%, a joint cap and the unprotected upper cap.
    minimum = flat(floor) * 0.8
    active_left = flat((e < -0.25 * se) & (e < -0.8 * floor))
    active_right = flat(e > 0.25 * se)

    def per_cell(a):
        return a.reshape(r.shape).mean(1)

    def expand(a):
        return np.repeat(a, r.shape[1])

    def objective(weights):
        a, b = (features @ weights.reshape(-1, 2)).T
        low = np.where(protected, 0.25, lower + np.clip(a, -0.12, 0.25))
        high = np.where(protected, protected_upper, np.minimum(3.4, upper + np.clip(b, -0.35, 0.28)))
        lmiss = expit((-residual - low) / 0.035) * active_left
        umiss = expit((residual - high) / 0.035) * active_right
        ml, mu = per_cell(lmiss), per_cell(umiss)
        gap = ml - mu
        excess = mu + ml - 0.014
        limit = 3 * np.maximum(excess - 0.009, 0.0)
        units = np.maximum(np.maximum(0.25, low - prediction), minimum / scale) + np.maximum(
            0.25, high + prediction
        )
        width = scale * units
        shortfall = np.maximum(per_cell(width - old_width) + 0.005, 0.0)
        loss = (
            np.mean(1.5 * gap**2 + excess**2 + limit**2 + 0.4 * shortfall**2)
            + 0.002 * width.mean()
            + 0.00005 * (weights @ weights)
        )
        penalty = (0.002 + 0.8 * expand(shortfall)) * scale
        dl = -lmiss * (1 - lmiss) / 0.035 * expand(2 * (1.5 * gap + excess + 3 * limit)) + penalty * (
            (low - prediction > 0.25) & ((low - prediction) * scale > minimum)
        )
        dh = -umiss * (1 - umiss) / 0.035 * expand(2 * (-1.5 * gap + excess + 3 * limit)) + penalty * (
            high + prediction > 0.25
        )
        dl *= (protected == 0) & (a > -0.12) & (a < 0.25)
        dh *= (protected == 0) & (b > -0.35) & (b < 0.28) & (high < 3.4)
        grad = (features.T @ np.column_stack((dl, dh))).ravel() / r.size + 0.0001 * weights
        return loss * 1e5, grad * 1e5

    result = minimize(
        objective, np.zeros(2 * features.shape[-1]), method="L-BFGS-B", jac=True, options={"maxiter": 70}
    )
    print("Calibration rows", r.size, "iterations", result.nit, "objective", result.fun)
    weights = result.x.reshape(-1, 2).round(2)
    # Development ablation removed the positive hinge and the lower reservation slope.
    weights[10, 0] = 0.0
    return weights[:-1].T


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--cache", action="store_true")
    args = parser.parse_args()
    batch.verify()
    jobs, _ = batch.base.source.work(args.cache, args.workers)
    dev = sorted(
        [j for j in jobs if j[0] in ("legacy51", "mix57") and (not j[-1] or j[1] % 2 == 0)],
        key=lambda j: (j[0], j[1] + 24 * j[-1]),
    )
    if len(dev) != 98:
        raise ValueError("Expected 49 development windows per frame")
    with ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(examples, dev))
    result = fit(rows)
    print(result)
    np.testing.assert_array_equal(result, [rule.LOW, rule.HIGH])


if __name__ == "__main__":
    main()
