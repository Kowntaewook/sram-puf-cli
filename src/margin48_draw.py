"""Fixed, unscored assignment streams on the two recorded windows."""

import numpy as np

import taper48_mixture as old
from margin48_external import CHANGES, COHORTS
from strata48_rare import setup
from strata48_replay import RARE, conditional

SEEDS = {"fresh": 20505011, "confirm": 20505021}


def matched(frames, name):
    labels = np.zeros(len(frames[0][0]), int)
    if name not in COHORTS["extra"]:
        for data, _ in old.matched(frames, labels, name):
            yield data
        return
    i = COHORTS["extra"].index(name)
    rng = np.random.default_rng(20509101 + i)
    f = frames[0][0]
    keep = np.ones(len(f), bool)
    for mask, n in zip(
        (f < 1, (f >= 1) & (f < 3), (f >= 6) & (f < 9)), ((3, 14, 3), (9, 2, 9))[i], strict=True
    ):
        keep[rng.choice(np.flatnonzero(mask), n, replace=False)] = False
    for scores, x in frames:
        yield scores[keep], x[keep]


def rare_draws(name, i, x, j, fast=True):
    from margin48_inverse import invert

    t, k = RARE[j]
    plan = setup(x, t, k)
    for sample, base in SEEDS.items():
        seed = (base + CHANGES.index(name) * 20) * 100 + 10 * i + j
        ids, cols, proposals = conditional(x, t, k, seed, 3000, plan, inverse=invert if fast else None)
        yield sample, seed, ids, cols, proposals
