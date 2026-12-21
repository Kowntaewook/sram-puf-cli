"""Pre-generated permutations for raw panels. No scores are fitted by this module."""

import numpy as np

from strata48_replay import RARE, conditional, prev

ORDINARY = 44007001
LOW = 45007001
DIRECT = 46007001
EXTRA = ((0.4, 36), (0.5, 24), (0.5, 36))
COUNT = 3000


def ordinary(i):
    return prev.draw(345, ORDINARY + i, 20000)


def early(x, i, j, *, fast=False, seed=None):
    seed = LOW if seed is None else seed
    t, k = RARE[j]
    inverse = None
    if fast:
        from margin48_inverse import invert

        inverse = invert
    return conditional(x, t, k, seed + 100 * i + j, COUNT, inverse=inverse)


def direct(x, i, *, seed=None):
    seed = DIRECT if seed is None else seed
    # Shared batches across targets. Retain matching draws in their original order.
    chunks = {key: [] for key in EXTRA}
    remain = dict.fromkeys(EXTRA, COUNT)
    tried = dict.fromkeys(EXTRA, 0)
    for j in range(200):
        if not any(remain.values()):
            break
        a, b = prev.draw(len(x), seed + 1000 * i + j, 20000)
        z = x[a, b]
        stops = {t: prev.stops(z, t) for t in {u for (u, v) in EXTRA if remain[u, v]}}
        for key in EXTRA:
            if not remain[key]:
                continue
            ix = np.flatnonzero(stops[key[0]] == key[1])[: remain[key]]
            chunks[key].append((a[ix], b[ix]))
            remain[key] -= len(ix)
            tried[key] += 20000 if remain[key] else int(ix[-1]) + 1
    if any(remain.values()):
        raise ValueError("Incomplete draws for moderate early stops.")
    return {
        key: (np.vstack([a for a, b in rows]), np.vstack([b for a, b in rows]), tried[key])
        for key, rows in chunks.items()
    }
