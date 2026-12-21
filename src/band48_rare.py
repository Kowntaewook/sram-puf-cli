"""Exact conditional rejection for a stop missed by ordinary Monte Carlo."""

from functools import cache
from itertools import permutations

import numpy as np

from order48_study import base


@cache
def schedules():
    # All equally likely permutations, with the original multiplicity.
    order = np.array(list(permutations(range(9))), dtype=np.int8)
    lookup = np.full(512, -1, dtype=np.int16)
    lookup[base.prev.budget.TRIPLE_MASK] = np.arange(84)
    block = np.asarray(base.boot.BLOCK)
    return lookup[base.prev.budget.BITS[order[:, block]].sum(2)]


def normalizer(patterns, sums, odds):
    # Each slot in this block is used twice before the first precision check.
    return 2 * np.log(sums)[patterns].sum(1) + np.log1p(2 * odds[patterns].sum(1))


def conditional(pairs, seed, *, center=3.85, rate=1.7, size=3000):
    """Sample uniform assignments conditional on reaching and passing 36.

    A schedule with columns c has unnormalized mass
      prod(S[c]) * (1 + sum(w[peak,c]/S[c]))
    over first-24 prefixes that contain the peak at most once. S is the
    total weight excluding the peak. Choosing the schedule with this mass,
    then a peak position or no peak, leaves joint proposal mass proportional
    to exp(rate * sum((z-center)^2)) per sequence. Reject duplicates. On
    failure of the 24 check this energy is at least 24*23*0.2**2 before
    multiplication by rate. Inverse thinning leaves a constant density.
    """
    x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
    peak = int(np.argmax(x.max(1)))
    energy = (x - center) ** 2
    w = np.exp(rate * energy)
    high = w[peak].copy()
    w[peak] = 0
    sums = w.sum(0)
    odds = high / sums
    cdf = np.cumsum(w / sums, axis=0).T.copy()
    cdf[:, -1] = 1
    patterns = schedules()
    log_mass = normalizer(patterns, sums, odds)
    probs = np.exp(log_mass - log_mass.max())
    probs /= probs.sum()
    schedule_cdf = probs.cumsum()
    schedule_cdf[-1] = 1
    rng = np.random.default_rng(seed)
    kept = []
    left = size
    batch = 16000
    for block in range(2000):
        idx = np.searchsorted(schedule_cdf, rng.random(batch))
        cols = np.tile(patterns[idx], (1, 2))
        cum = np.cumsum(odds[cols], axis=1)
        u = rng.random(batch) * (1 + cum[:, -1])
        position = (cum <= u[:, None]).sum(1)
        draws = rng.random(cols.shape)
        # Offset the CDF of each triple by two to use one binary search.
        flat = (cdf + 2 * np.arange(len(cdf))[:, None]).ravel()
        first = (np.searchsorted(flat, draws + 2 * cols, side="right") % len(x)).astype(np.int16)
        has = np.flatnonzero(position < 24)
        first[has, position[has]] = peak
        ok = (np.diff(np.sort(first, axis=1), axis=1) > 0).all(1)
        e = energy[first, cols].sum(1)
        # Tiny slack for floating-point comparisons at the exact cutoff.
        floor = 24 * 23 * 0.2**2 - 1e-9
        keep = np.flatnonzero(ok & (np.log1p(-rng.random(batch)) <= rate * (floor - e)))
        if not len(keep):
            continue
        prefix = first[keep]
        # Uniform random order on the remaining boards, independently by row.
        ranks = rng.random((len(keep), len(x)))
        np.put_along_axis(ranks, prefix, 2.0, axis=1)
        rest = np.argsort(ranks, axis=1)[:, :24].astype(np.int16)
        a = np.hstack((prefix, rest))
        b = np.tile(cols[keep], (1, 2))
        take = np.flatnonzero(base.prev.stops(x[a, b], 0.2) == 36)[:left]
        if not len(take):
            continue
        if np.any(e[keep[take]] < floor):
            raise ArithmeticError("Invalid rejection envelope.")
        kept.append((a[take], b[take]))
        left -= len(take)
        if not left:
            ids, triples = (np.vstack(items) for items in zip(*kept, strict=True))
            return ids, triples, block * batch + int(keep[take[-1]]) + 1
    raise RuntimeError("Insufficient accepted conditional samples.")
