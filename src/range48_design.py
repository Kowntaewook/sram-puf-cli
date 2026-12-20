"""Prespecified compositions and assignment streams. No scoring code."""

import robust48_follow as prior

ADDED = {
    "lower_mix": (14, 6, 3, 2),
    "upper_mix": (3, 6, 14, 2),
    "central_mix": (6, 2, 6, 12),
    "middle_mix": (7, 12, 4, 6),
}
CHANGES = (*prior.CHANGES, *ADDED)
COHORTS = {**prior.COHORTS, "previous": prior.CHANGES, "held": tuple(ADDED), "combined": CHANGES}
OUT = prior.PARENT.parent / "range48"
schemes = prior.schemes
SEEDS = {"fresh": 23005011, "confirm": 23005021}


def seed(name, sample):
    return (SEEDS[sample] + 20 * CHANGES.index(name)) * 100


def write(name, rows):
    from residual48_study import write as save

    save(name, list(rows), folder=OUT)


def matched(frames, name):
    if name not in ADDED:
        yield from prior.matched(frames, name)
        return
    import numpy as np

    f = frames[0][0]
    rng = np.random.default_rng(23009101 + tuple(ADDED).index(name))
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


COMPARED = ("guard", "robust", "range")
FOLD_METHODS = (*COMPARED, "natural")
METHODS = (*FOLD_METHODS, "uncapped", "point_only", "width_only", "recentered")
