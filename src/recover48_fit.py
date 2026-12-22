"""Rebuild the frozen portable trees on development draws only."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import recall48_batch as previous
import recover48 as rule
import recover48_design as design


def examples(job):
    _, _, data, sizes, _, _ = job
    f = design.Survey(data, sizes)
    run = previous.stream(job, 8)
    out = []
    for j, (target, n) in enumerate(rule.PREFIX.items()):
        stops = f.decisions(target)
        paid = np.maximum(n, stops)
        for b in np.unique(paid):
            available = np.flatnonzero(paid == b)
            rng = run.rng(6, j, len(np.unique(stops[available])), int(b), 0)
            ids = rng.choice(available, 5000)
            obs, (picks, _) = f.draw(ids, n, int(b), rng, check=True)
            take = slice(0, 1000)
            stats = tuple(v[take] for v in obs[0][0][0][0])
            full = np.column_stack((f.pilots[ids[take]], picks[take, : n - 3]))
            x = design.features(*(v[take] for v in obs[1]), sizes, stats, f.offsets[full], n, b)
            point, B, W, P = stats
            # Development labels only.
            top = np.zeros(f.N, dtype=int)
            top[np.argsort(-f.y, kind="stable")[: int(np.ceil(0.05 * f.N))]] = 1
            sparse = (top[f.pilots[ids[take]]].sum(1) + top[picks[take]].sum(1)) <= 1
            out.append(
                (
                    int(b),
                    np.column_stack([x, (f.truth - point) / np.sqrt(np.maximum(B, P) + W), sparse]).astype(
                        "f4"
                    ),
                )
            )
    return out


def portable(model):
    trees = []
    for (tree,) in model._predictors:
        trees.append(
            [
                [-1, float(k["value"]), 0, 0]
                if k["is_leaf"]
                else [int(k["feature_idx"]), float(k["num_threshold"]), int(k["left"]), int(k["right"])]
                for k in tree.nodes
            ]
        )
    return [float(model._baseline_prediction[0, 0]), trees]


def fit(rows):
    from sklearn.ensemble import (
        HistGradientBoostingClassifier,
        HistGradientBoostingRegressor,
    )

    models = {}
    for b in rule.LIMITS:
        data = np.concatenate([v for job in rows for count, v in job if count == b])
        x = np.ascontiguousarray(data[:, :-2])
        opts = {
            "max_leaf_nodes": 12,
            "learning_rate": 0.15,
            "l2_regularization": 1,
            "random_state": 75,
            "early_stopping": False,
        }
        reg = HistGradientBoostingRegressor(max_iter=60, **opts).fit(x, data[:, -2])
        clf = HistGradientBoostingClassifier(max_iter=65, **opts).fit(x, data[:, -1] > 0)
        models[str(b)] = [portable(reg), portable(clf)]
        for estimator, predictor in zip((reg.predict, clf.decision_function), models[str(b)], strict=True):
            np.testing.assert_allclose(
                estimator(x[::100]), [rule.tree_sum(predictor, row) for row in x[::100]], atol=1e-10
            )
        print(b, len(x), flush=True)
    return {"fields": rule.FIELDS, "models": models}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cache", action="store_true")
    parser.add_argument("--output", type=str, required=True)
    args = parser.parse_args()
    previous.verify()
    jobs, _ = previous.base.source.work(args.cache, args.workers)
    dev = sorted([j for j in jobs if not j[-1] and j[0] in ("legacy51", "mix57")], key=lambda j: j[:2])
    if len(dev) != 48:
        raise ValueError("Expected two development frames with 24 windows")
    with ProcessPoolExecutor(args.workers) as pool:
        model = fit(list(pool.map(examples, dev)))
    with open(args.output, "x") as file:
        json.dump(model, file, allow_nan=False, separators=(",", ":"))
        file.write("\n")


if __name__ == "__main__":
    main()
