"""Paired Monte Carlo uncertainty on the 31 preselected external cells."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from statistics import NormalDist

import numpy as np

from strata48_replay import LABELS, RARE, conditional, prev
from taper48_batch import extra
from taper48_external import CHANGES
from taper48_groups import labels
from taper48_mixture import matched
from taper48_report import REFERENCES
from taper48_study import write


def paired(errors, group_size):
    old, new = errors.T
    gain = old - new
    total = old + new
    # |old mean| > |new mean| iff the difference and sum have matching signs.
    z = NormalDist().inv_cdf(1 - 0.05 / (2 * 3 * group_size))
    result = {}
    for name, v in [("diff", gain), ("sum", total), ("mse", gain * total)]:
        mu = v.mean()
        se = v.std(ddof=1) / np.sqrt(len(v))
        result.update({name: mu, name + "_se": se, name + "_lo": mu - z * se, name + "_hi": mu + z * se})

    def sign(k):
        return int(result[k + "_lo"] > 0) - int(result[k + "_hi"] < 0)

    bias = sign("diff") * sign("sum")
    rmse = sign("mse")
    return dict(
        trials=len(old),
        previous_bias=old.mean(),
        bias_pp=new.mean(),
        previous_rmse=np.sqrt((old**2).mean()),
        rmse_pp=np.sqrt((new**2).mean()),
        increment_variance=gain.var(),
        twice_covariance=-2 * ((old - old.mean()) * (gain - gain.mean())).mean(),
        square_change=new.mean() ** 2 - old.mean() ** 2,
        **result,
        supported_gain=int(bias == 1 and rmse == 1),
        supported_loss=int(bias == -1 and rmse == -1),
    )


def sample(job):
    label, key, phase, f, x = job
    name, panel, t, k = key
    n = prev.PREFIX[t]
    seed = (20304111 if phase == "historical" else 20403011) + 20 * CHANGES.index(name)

    def stream(s):
        if (t, k) in RARE:
            ids, cols, _ = conditional(x, t, k, s * 100 + 10 * LABELS.index(panel) + RARE.index((t, k)), 3000)
            yield ids, cols
        else:
            for j in range(5):
                ids, cols = prev.draw(len(f), s * 100 + 50 + j, 10000)
                mask = prev.stops(x[ids, cols], t) == k
                if mask.any():
                    yield ids[mask], cols[mask]

    names = [REFERENCES[label], "joint", "taper"]
    results = []
    for s in (seed, seed + 10):
        for ids, cols in stream(s):
            points = {
                method: u
                for method, u, _, _ in extra(f[ids[:, :n]], x[ids[:, :k], cols[:, :k]], len(f), t, k)
            }
            results.append(np.column_stack([points[m] - f.mean() for m in names]))
    errors = np.vstack(results)
    for a, b in [(0, 1)] if phase == "historical" else [(0, 2), (1, 2)]:
        yield_row = dict(
            phase=phase,
            group=label,
            change=name,
            panel=panel,
            target=t,
            stop=k,
            reference=names[a],
            method=names[b],
            **paired(errors[:, [a, b]], 31 if phase == "historical" else 62),
        )
        yield yield_row


def score(job):
    return list(sample(job))


def run(path, workers):
    prev.verify()
    _, first, later = prev.authentimem(path)
    frames = [prev.prepare(r)[:2] for r in (first, later)]
    jobs = []
    for label in REFERENCES:
        for key in sorted(labels()[label]):
            pairs = list(matched(frames, np.zeros(len(first), int), key[0]))
            frame = pairs[LABELS.index(key[1])][0]
            for phase in ("historical", "evaluation"):
                jobs.append((label, key, phase, *frame))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = [row for group in pool.map(score, jobs) for row in group]
    write("pairs", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    run(args.data, args.workers)
