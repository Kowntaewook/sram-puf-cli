"""Paired external comparisons on the eight development mixtures and three new removal plans."""

import argparse
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import shift48_mixture as previous
from response48_external import CHANGES, HELD, WEIGHTS
from response48_pilot import design
from response48_study import write
from shift48_external import radius
from strata48_replay import LABELS, prev, replay

METHODS = ('partial', 'tilt_free', 'constant', 'response')


def matched(frames, labels, name):
    if name not in HELD:
        yield from previous.matched(frames, labels, name)
        return
    f = frames[0][0]
    low, mid, upper = ((15, 0, 5), (5, 0, 15), (0, 10, 10))[HELD.index(name)]
    keep = np.ones(len(f), bool)
    rng = np.random.default_rng(20303320 + HELD.index(name))
    for mask, n in ((f < 1, low), ((f >= 1) & (f < 3), mid), ((f >= 6) & (f < 9), upper)):
        keep[rng.choice(np.flatnonzero(mask), n, replace=False)] = False
    for scores, x in frames:
        yield (scores[keep], x[keep]), np.bincount(labels[keep])


def extra(y, z, total, t, k):
    yield next(row for row in previous.extra(y, z, total, t, k) if row[0] == 'partial')
    x, base = design(y, z, t, k)
    h = np.full(len(y), radius(total, t, k))
    for method, point in (
        ('tilt_free', base),
        ('constant', base - (0.05 if t <= 0.3 and k < 48 else 0)),
        ('response', x @ WEIGHTS),
    ):
        point = np.clip(point, 0.0, 100.0)
        yield method, point, point, h


def run(path, workers):
    prev.verify()
    audit, first, later = prev.authentimem(path)
    makers = [r['maker'] for r in audit]
    if makers != sorted(makers):
        raise ValueError('Inventory order changed.')
    labels = np.repeat(np.unique(makers, return_inverse=True)[1], [r['devices'] for r in audit])
    frames = [prev.prepare(a)[:2] for a in (first, later)]
    tables = defaultdict(list)
    for j, name in enumerate(CHANGES):
        data, inventory = zip(*matched(frames, labels, name), strict=True)

        def save(key, rows, name=name, data=data):
            sizes = {l: len(pair[0]) for l, pair in zip(LABELS, data, strict=True)}
            tables[key].extend(dict(change=name, total=sizes[r['panel']], **r) for r in rows)

        plan = SimpleNamespace(
            seeds={'fresh': 20303011 + 20 * j, 'confirm': 20303021 + 20 * j},
            methods=METHODS,
            extra=extra,
            write=save,
        )
        replay(data, inventory, workers, 'adaptive', plan, batches=5, count=3000)
        print('Scored', name, flush=True)
    for key, rows in tables.items():
        write(key, rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--data', type=Path, required=True)
    args = parser.parse_args()
    run(args.data, args.workers)
