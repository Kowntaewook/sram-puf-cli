"""Replay conditional and ordinary assignments on existing chips with two new removals."""

import argparse
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import joint48_mixture as previous
from strata48_replay import LABELS, prev, replay
from taper48_batch import METHODS, extra
from taper48_external import CHANGES, COHORTS
from taper48_study import write


def matched(frames, labels, name):
    if name not in COHORTS["challenge"]:
        yield from previous.matched(frames, labels, name)
        return
    f = frames[0][0]
    i = COHORTS["challenge"].index(name)
    low, mid, upper = ((12, 6, 2), (2, 6, 12))[i]
    rng = np.random.default_rng(20408111 + i)
    keep = np.ones(len(f), bool)
    for mask, n in ((f < 1, low), ((f >= 1) & (f < 3), mid), ((f >= 6) & (f < 9), upper)):
        keep[rng.choice(np.flatnonzero(mask), n, replace=False)] = False
    for scores, x in frames:
        yield (scores[keep], x[keep]), np.bincount(labels[keep])


def run(path, workers):
    prev.verify()
    audit, first, later = prev.authentimem(path)
    makers = [r["maker"] for r in audit]
    if makers != sorted(makers):
        raise ValueError("Inventory order changed.")
    labels = np.repeat(np.unique(makers, return_inverse=True)[1], [r["devices"] for r in audit])
    frames = [prev.prepare(a)[:2] for a in (first, later)]
    tables = defaultdict(list)
    offset = 20403011
    for j, name in enumerate(CHANGES):
        data, inventory = zip(*matched(frames, labels, name), strict=True)

        def save(key, rows, name=name, data=data):
            sizes = {l: len(pair[0]) for l, pair in zip(LABELS, data, strict=True)}
            tables[key].extend(dict(change=name, total=sizes[r["panel"]], **r) for r in rows)

        plan = SimpleNamespace(
            seeds={"fresh": offset + 20 * j, "confirm": offset + 10 + 20 * j},
            methods=METHODS,
            extra=extra,
            write=save,
        )
        replay(data, inventory, workers, "adaptive", plan, batches=5, count=3000)
        print("Scored", name, flush=True)
    for key, rows in tables.items():
        write(key, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--data", type=Path, required=True)
    args = parser.parse_args()
    run(args.data, args.workers)
