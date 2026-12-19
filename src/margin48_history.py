"""Paired Monte Carlo uncertainty on the 55 historical losses with selection across 408 and 11 cells."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from margin48_groups import labels
from margin48_inverse import invert
from margin48_report import REFERENCES
from margin48_study import write
from strata48_replay import LABELS, RARE, conditional, prev
from taper48_batch import extra
from taper48_external import CHANGES
from taper48_mixture import matched
from taper48_pairs import paired


def sample(job):
    label, key, f, x, fast = job
    name, panel, t, k = key
    n = prev.PREFIX[t]
    seed = 20403011 + 20 * CHANGES.index(name)

    def stream(s):
        if (t, k) in RARE:
            ids, cols, _ = conditional(
                x,
                t,
                k,
                s * 100 + 10 * LABELS.index(panel) + RARE.index((t, k)),
                3000,
                inverse=invert if fast else None,
            )
            yield ids, cols
        else:
            for j in range(5):
                ids, cols = prev.draw(len(f), s * 100 + 50 + j, 10000)
                mask = prev.stops(x[ids, cols], t) == k
                if mask.any():
                    yield ids[mask], cols[mask]

    names = [REFERENCES[label], "taper"]
    errors = []
    for s in (seed, seed + 10):
        for ids, cols in stream(s):
            points = {m: v for m, v, _, _ in extra(f[ids[:, :n]], x[ids[:, :k], cols[:, :k]], len(f), t, k)}
            errors.append(np.column_stack([points[m] - f.mean() for m in names]))
    return dict(
        group=label,
        change=name,
        panel=panel,
        target=t,
        stop=k,
        reference=names[0],
        method=names[1],
        **paired(np.vstack(errors), 419),
    )


def run(first, later, workers, fast):
    frames = [prev.prepare(r)[:2] for r in (first, later)]
    jobs = []
    for label in REFERENCES:
        for key in sorted(labels()[label]):
            pairs = list(matched(frames, np.zeros(len(first), int), key[0]))
            frame = pairs[LABELS.index(key[1])][0]
            jobs.append((label, key, *frame, fast))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        write("history_pairs", list(pool.map(sample, jobs)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    run(first, later, args.workers, not args.portable)
