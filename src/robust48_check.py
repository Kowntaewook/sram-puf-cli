"""One post-hoc check of the adjusted lower-bound miss. Never merged into the original trials."""

import argparse
from pathlib import Path

import numpy as np

from margin48_inverse import invert
from residual48_study import lower
from robust48_batch import predictions
from robust48_follow import CHANGES, matched, write
from strata48_rare import conditional, setup
from strata48_replay import LABELS, PREFIX, prev


def check(first, later, fast=True):
    t, k = 0.3, 24
    name = "thin_low"
    f, x = next(matched([prev.prepare(a)[:2] for a in (first, later)], name))
    plan = setup(x, t, k)
    for seed in (22103101, 22103102):
        ids, cols, proposed = conditional(x, t, k, seed, 20000, plan, inverse=invert if fast else None)
        y = f[ids[:, : PREFIX[t]]]
        z = x[ids[:, :k], cols[:, :k]]
        values = predictions(y, z, len(f), t, k, followup=True)
        for method in ("guard", "natural", "first", "robust"):
            p, c, h = values[method]
            e = p - f.mean()
            hits = int((abs(c - f.mean()) <= h).sum())
            yield {
                "change": name,
                "panel": LABELS[0],
                "target": t,
                "stop": k,
                "seed": seed,
                "method": method,
                "proposals": proposed,
                "trials": len(e),
                "hits": hits,
                "coverage_pct": 100 * hits / len(e),
                "global_low_pct": lower(hits, len(e), 2664 + 24 * len(CHANGES)),
                "width_pp": 2 * h.mean(),
                "bias_pp": e.mean(),
                "rmse_pp": np.sqrt(np.mean(e**2)),
            }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, a, b = prev.authentimem(args.data)
    write("recheck", check(a, b, not args.portable))
