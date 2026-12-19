"""Post-comparison precision check for all 42 historical cells at 0.2 pp and 36.
Freeze 18,000 additional conditional draws per cell and 84 paired comparisons.
Keep this separate from the two replays, their natural estimates and costs.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from margin48_inverse import invert
from pool48_batch import predictions
from pool48_draw import matched
from pool48_report import groups
from pool48_study import write
from strata48_replay import LABELS, conditional, prev
from taper48_pairs import paired


def repeat(job):
    j, name, panel, frames, fast = job
    t, k = 0.2, 36
    seed = 20909701 + j
    f, x = list(matched(frames, name))[LABELS.index(panel)]
    ids, cols, proposals = conditional(x, t, k, seed, 18000, inverse=invert if fast else None)
    if np.any(np.diff(np.sort(ids, axis=1), axis=1) == 0) or np.any(prev.stops(x[ids, cols], t) != k):
        raise ValueError("Invalid conditional assignment.")
    b = predictions(f[ids[:, :k]], x[ids[:, :k], cols[:, :k]], len(f), t, k, guard=True)
    observed = f.mean()
    point, mid, h = b["guard"]
    return [
        dict(
            change=name,
            panel=panel,
            target=t,
            stop=k,
            group="focus9" if j < 9 else "other33",
            method="guard",
            reference=m,
            seed=seed,
            proposals=proposals,
            coverage_pct=100 * np.mean(abs(mid - observed) <= h),
            width_pp=2 * h[0],
            **paired(np.column_stack([b[m][0], point]) - observed, 84),
        )
        for m in ("shrink", "select")
    ]


def run(first, later, workers, fast):
    frames = [prev.prepare(a)[:2] for a in (first, later)]
    keys = [k[:2] for k in sorted(groups()["focus9"])]
    keys.extend(k[:2] for k in sorted(groups()["other33"]))
    jobs = [(j, name, p, frames, fast) for j, (name, p) in enumerate(keys)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = [r for block in pool.map(repeat, jobs) for r in block]
    write("repeat", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    run(first, later, args.workers, not args.portable)
