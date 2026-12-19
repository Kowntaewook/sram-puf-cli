"""Fixed, unscored assignment streams on the two recorded windows."""

import numpy as np

import natural48_draw as old
from robust48_design import EXTRA, SEEDS, seed
from strata48_rare import setup
from strata48_replay import RARE, conditional


def matched(frames, name):
    if name not in tuple(EXTRA):
        yield from old.matched(frames, name)
        return
    i = tuple(EXTRA).index(name)
    rng = np.random.default_rng(21409101 + i)
    f = frames[0][0]
    keep = np.ones(len(f), bool)
    for mask, n in zip(
        (f < 1, (f >= 1) & (f < 3), (f >= 6) & (f < 9), (f >= 3) & (f < 6)), EXTRA[name], strict=True
    ):
        keep[rng.choice(np.flatnonzero(mask), n, replace=False)] = False
    for scores, x in frames:
        yield scores[keep], x[keep]


def rare_draws(name, i, x, j, fast=True):
    from margin48_inverse import invert

    t, k = RARE[j]
    plan = setup(x, t, k)
    for sample in SEEDS:
        key = seed(name, sample) + 10 * i + j
        ids, cols, proposals = conditional(x, t, k, key, 3000, plan, inverse=invert if fast else None)
        yield sample, key, ids, cols, proposals
