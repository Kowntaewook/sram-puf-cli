"""Replay conditional and ordinary assignments on existing chips with two new removals."""

import argparse
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import response48_mixture as previous
from joint48_external import CHANGES, COHORTS
from joint48_external import WEIGHTS as COEF
from joint48_pilot import matrix
from joint48_study import write
from response48_external import RESIDUAL, WEIGHTS
from response48_pilot import design
from shift48_external import radius
from strata48_replay import LABELS, prev, replay

METHODS = ('partial', 'tilt_free', 'response', 'stable', 'simple', 'joint')


def matched(frames, labels, name):
    if name not in COHORTS['unseen']:
        yield from previous.matched(frames, labels, name)
        return
    f = frames[0][0]
    i = COHORTS['unseen'].index(name)
    low, mid, upper = ((5, 10, 5), (8, 4, 8))[i]
    rng = np.random.default_rng(20304511 + i)
    keep = np.ones(len(f), bool)
    for mask, n in ((f < 1, low), ((f >= 1) & (f < 3), mid), ((f >= 6) & (f < 9), upper)):
        keep[rng.choice(np.flatnonzero(mask), n, replace=False)] = False
    for scores, x in frames:
        yield (scores[keep], x[keep]), np.bincount(labels[keep])


def extra(y, z, total, t, k):
    yield next(previous.extra(y, z, total, t, k))
    basis, tilt = design(y, z, t, k)
    stable = tilt + basis @ RESIDUAL
    direct = basis @ WEIGHTS
    simple = tilt if t == 0.5 else direct if (t, k) == (0.2, 36) else stable
    x = matrix(y, z, t, k, stable, tilt)
    h = np.full(len(y), radius(total, t, k))
    for method, point in [
        ('tilt_free', tilt),
        ('response', direct),
        ('stable', stable),
        ('simple', simple),
        ('joint', stable + x @ COEF),
    ]:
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
    offset = 20304111
    for j, name in enumerate(CHANGES):
        data, inventory = zip(*matched(frames, labels, name), strict=True)

        def save(key, rows, name=name, data=data):
            sizes = {l: len(pair[0]) for l, pair in zip(LABELS, data, strict=True)}
            tables[key].extend(dict(change=name, total=sizes[r['panel']], **r) for r in rows)

        plan = SimpleNamespace(
            seeds={'fresh': offset + 20 * j, 'confirm': offset + 10 + 20 * j},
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
