"""Check all 24 stop cells again under two changes of score composition."""

import argparse
from collections import defaultdict
from functools import partial
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import strata48_replay as replay
from variance48_replay import Anonymous, extra, write


def frames_after(frames, labels, change):
    for i, (f, x) in enumerate(frames):
        keep = np.ones(len(f), bool)
        if change != 'original':
            j = ('thin_low', 'thin_high').index(change)
            rng = np.random.default_rng(20301671 + 2 * i + j)
            ids = rng.permutation(np.flatnonzero(f < 1 if not j else f >= 9))
            keep[ids[: len(ids) // 2]] = False
        # Only the legacy adaptive comparison uses these totals.
        yield (f[keep], x[keep]), np.bincount(labels[keep])


def run(path, workers):
    replay.prev.verify()
    audit, first, later = replay.prev.authentimem(path)
    makers = [r['maker'] for r in audit]
    if makers != sorted(makers):
        raise ValueError('Inventory order changed.')
    labels = np.repeat(np.unique(makers, return_inverse=True)[1], [r['devices'] for r in audit])
    frames = [replay.prev.prepare(a)[:2] for a in (first, later)]
    tables = defaultdict(list)
    for j, name in enumerate(('original', 'thin_low', 'thin_high')):
        data, inventory = zip(*frames_after(frames, labels, name), strict=True)

        def save(key, rows, name=name, data=data):
            sizes = {l: len(pair[0]) for l, pair in zip(replay.LABELS, data, strict=True)}
            tables[key].extend(dict(change=name, total=sizes[r['panel']], **r) for r in rows)

        plan = SimpleNamespace(
            seeds={'fresh': 20301711 + 20 * j, 'confirm': 20301721 + 20 * j},
            methods=(*Anonymous.methods, 'partial', 'partial_stop'),
            extra=partial(extra, followup=True),
            write=save,
        )
        replay.replay(data, inventory, workers, 'adaptive', plan, batches=5, count=3000)
        print('Scored', name, flush=True)
    for key, rows in tables.items():
        write(key.replace('external', 'mixture'), rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    run(args.data, args.workers)
