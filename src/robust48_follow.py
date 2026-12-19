"""Follow-up assignments with two untouched composition masks."""

import robust48_design as initial

COMPARED = initial.COMPARED
FOLD_METHODS = (*initial.FOLD_METHODS, "first")
METHODS = (*initial.METHODS, "first")
schemes = initial.schemes
FIRST = initial.CHANGES
GROUPS = initial.COHORTS
PARENT = initial.OUT

ADDED = {"broad_upper": (8, 4, 10, 3), "broad_central": (4, 8, 3, 10)}
CHANGES = (*FIRST, *ADDED)
COHORTS = {**GROUPS, "additional": tuple(ADDED), "combined": CHANGES}
OUT = PARENT / "followup"
SEEDS = {"fresh": 22005011, "confirm": 22005021}


def seed(name, sample):
    return (SEEDS[sample] + 20 * CHANGES.index(name)) * 100


def write(name, rows):
    from residual48_study import write as save

    save(name, list(rows), folder=OUT)


def matched(frames, name):
    import numpy as np

    import robust48_draw as original

    if name not in ADDED:
        yield from original.matched(frames, name)
        return
    f = frames[0][0]
    rng = np.random.default_rng(22009101 + tuple(ADDED).index(name))
    keep = np.ones(len(f), bool)
    for mask, n in zip(
        (f < 1, (f >= 1) & (f < 3), (f >= 6) & (f < 9), (f >= 3) & (f < 6)), ADDED[name], strict=True
    ):
        keep[rng.choice(np.flatnonzero(mask), n, replace=False)] = False
    for scores, x in frames:
        yield scores[keep], x[keep]


def rare_draws(name, i, x, j, fast=True):
    from margin48_inverse import invert
    from strata48_rare import setup
    from strata48_replay import RARE, conditional

    t, k = RARE[j]
    plan = setup(x, t, k)
    for sample in SEEDS:
        key = seed(name, sample) + 10 * i + j
        ids, cols, proposals = conditional(x, t, k, key, 3000, plan, inverse=invert if fast else None)
        yield sample, key, ids, cols, proposals
