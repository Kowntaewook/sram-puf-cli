"""Fit the unprotected upper residual quantile on preselected stream 9 draws."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import recover48_batch as previous
import recover48_design as design
import tailfit48 as rule
from recover48_fit import portable


def examples(job):
    _, _, data, sizes, _, _ = job
    f = design.Survey(data, sizes)
    run = previous.stream(job, 9)
    out = []
    for j, (target, n) in enumerate(rule.PREFIX.items()):
        rng = run.rng(6, j, 1, 48, 0)
        av = np.flatnonzero(f.decisions(target) == 48)
        pilots = rng.choice(av, 5000)
        obs, (picks, _) = f.draw(pilots, n, 48, rng, check=True)
        take = slice(0, 1000)
        stats = tuple(v[take] for v in obs[0][0][0][0])
        full = np.column_stack((f.pilots[pilots[take]], picks[take, : n - 3]))
        x = design.features(*(v[take] for v in obs[1]), sizes, stats, f.offsets[full], n, 48)
        pred = design.evaluate(x, *design.packed(48, 0))
        score = 1 / (1 + np.exp(-design.evaluate(x, *design.packed(48, 1))))
        point, B, W, P = stats
        scale = np.sqrt(np.maximum(B, P) + W)
        # Retain the development table's single-precision input and target arithmetic.
        z = (f.truth - point).astype("f4") / scale.astype("f4") - pred.astype("f4")
        out.append(np.column_stack((x, pred, score, z)).astype("f4"))
    return np.vstack(out)


def fit(rows):
    from sklearn.ensemble import HistGradientBoostingRegressor

    data = np.concatenate(rows)
    x = np.ascontiguousarray(data[:, :-1])
    reg = HistGradientBoostingRegressor(
        loss="quantile",
        quantile=0.98,
        learning_rate=0.15,
        max_iter=55,
        max_leaf_nodes=12,
        l2_regularization=1,
        random_state=75,
        early_stopping=False,
    )
    reg.fit(x, data[:, -1])
    result = portable(reg)
    np.testing.assert_allclose(
        reg.predict(x[::100]), [rule.prior.tree_sum(result, row) for row in x[::100]], atol=1e-10
    )
    print(len(rows), len(x))
    return {"fields": rule.FIELDS, "upper": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cache", action="store_true")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    previous.verify()
    jobs, _ = previous.base.source.work(args.cache, args.workers)
    dev = sorted(
        [j for j in jobs if j[0] in ("legacy51", "mix57") and (not j[-1] or j[1] % 2 == 0)],
        key=lambda j: (j[0], j[1] + 24 * j[-1]),
    )
    if len(dev) != 98:
        raise ValueError("Expected 49 development windows in each of two frames")
    with ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(examples, dev))
    result = fit(rows)
    with open(args.output, "x") as file:
        json.dump(result, file, allow_nan=False, separators=(",", ":"))
        file.write("\n")


if __name__ == "__main__":
    main()
