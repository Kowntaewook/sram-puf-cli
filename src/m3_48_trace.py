"""Post hoc trace of the observed M3 failure. This never changes or selects an estimator."""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

import boot
import m3_48_study as study
import pool48_batch as pool
from response48_pilot import design


def trace(matrices):
    study.verify_model()
    rows = []
    for i, pairs in enumerate(matrices):
        f = pairs.mean(1)
        truth = f.mean()
        x = pairs[:, boot.TRIPLE_PAIRS].mean(2)
        start, end = study.source.WINDOWS[i]
        cells = defaultdict(list)
        for seed in study.SEEDS.values():
            for b in range(5):
                ids, _, z = study.draw(x, study.block_seed(seed, i, b), study.BATCH)
                if not np.all(study.prev.stops(z, min(study.TARGETS)) == 24):
                    raise ValueError("This diagnostic is specific to the all-24 M3 result.")
                for t in study.TARGETS:
                    y = f[ids[:, : study.PREFIX[t]]]
                    reached = z[:, :24]
                    prior = pool.predictions(y, reached, len(f), t, 24, guard=True)
                    current = study.frozen.predictions(y, reached, len(f), t, 24)
                    _, tilt = design(y, reached, t, 24)
                    inputs = {"prefix": y.mean(1), "tilt_free": np.clip(tilt, 0, 100)}
                    inputs.update({m: prior[m][0] for m in ("taper", "margin", "guard")})
                    inputs.update({m: current[m][0] for m in ("natural", "robust", "balanced")})
                    _, mid, h = current["balanced"]
                    for name, p in inputs.items():
                        cells[t, name].append((p, mid + h))
        for (t, name), batches in cells.items():
            p, upper = (np.concatenate(col) for col in zip(*batches, strict=True))
            err = p - truth
            rows.append(
                {
                    "window": f"{start:02d}_{end:02d}",
                    "target": t,
                    "stage": name,
                    "trials": len(p),
                    "truth_pct": truth,
                    "estimate_pct": p.mean(),
                    "bias_pp": err.mean(),
                    "abs_bias_pp": abs(err.mean()),
                    "rmse_pp": np.sqrt((err**2).mean()),
                    "max_upper_pct": upper.max() if name == "balanced" else None,
                    "below_reference": int((upper < truth).sum()) if name == "balanced" else None,
                }
            )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=4)
    args = parser.parse_args()
    _, matrices = study.source.load(args.data, args.workers)
    study.write({"trace": trace(matrices)})
