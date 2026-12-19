"""Exact rejection draws for rare external stops under the original design.

Only the simulator sees this table. A Gaussian tilt on each slot concentrates
proposals near low sample variances. Undo it before accepting a draw.
"""

from functools import lru_cache
from itertools import permutations

import numpy as np

from residual48_external import boot, budget, stops


@lru_cache(maxsize=1)
def designs():
    order = np.array(list(permutations(range(9))), dtype=np.int16)
    lookup = np.full(512, -1, dtype=np.int16)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    return lookup[budget.BITS[order[:, np.asarray(boot.BLOCK)]].sum(2)]


@lru_cache(maxsize=1)
def permutation_groups():
    blocks = designs()
    kinds, inv = np.unique(np.sort(blocks, axis=1), axis=0, return_inverse=True)
    groups = np.argsort(inv.reshape(-1), kind='stable').reshape(len(kinds), -1)
    if not np.all(inv.reshape(-1)[groups] == np.arange(len(kinds))[:, None]):
        raise ValueError('Nonuniform design multiplicity.')
    return kinds, groups


def setup(triples, t, k):
    # Each of the twelve columns repeats k/12 times. Z is the one-slot partition sum.
    # Minimize the envelope across a fixed range of tilts via its log derivative.
    step = 0.25
    grid = np.arange(-8 * step, triples.max() + 9 * step, step)
    sq = (grid[:, None, None] - triples.T) ** 2
    limit = k * (k - 1) * t * t
    lo, hi = 0.0, 2.0
    for _ in range(24):
        lam = (lo + hi) / 2
        mass = np.exp(-lam * sq)
        z = mass.sum(2)
        # Each position averages uniformly over the 84 possible triples.
        logw = k * np.log(z).mean(1)
        avg = (mass * sq).sum(2) / z
        moment = np.average(avg.mean(1), weights=np.exp(logw - logw.max()))
        if k * moment > limit:
            lo = lam
        else:
            hi = lam
    # Use the exact permutation weights for the actual proposals.
    kinds, groups = permutation_groups()
    logw = (k // 12) * np.log(z)[:, kinds].sum(2)
    cdf = np.exp(logw - logw.max()).ravel().cumsum()
    cdf /= cdf[-1]
    per = np.cumsum(mass, axis=2)
    per /= per[:, :, -1:]
    return lam, step, grid, limit, cdf, groups, per


def conditional(triples, t, k, seed, count, plan=None, *, inverse=None):
    """Distinct chips, uniform shared permutation, first eligible stop k."""
    if len(triples) < 48 or count <= 0 or k not in (24, 36) or t not in (0.2, 0.3, 0.4, 0.5):
        raise ValueError('Expected an early stop.')
    lam, step, grid, limit, cdf, groups, per = plan or setup(triples, t, k)
    blocks = designs()
    rng = np.random.default_rng(seed)
    total = len(triples)
    ids, cols = [], []
    done = proposals = 0
    # At least eight points on either side of any possible sample mean.
    bound = 2 * np.exp(-lam * k * (step * np.arange(1, 9)) ** 2).sum()
    while done < count:
        size = 8192
        a, b = divmod(np.searchsorted(cdf, rng.random(size)), len(groups))
        jj = groups[b, rng.integers(groups.shape[1], size=size)]
        ix = np.tile(blocks[jj], (1, k // 12))
        # Invert each slot's CDF by bisection, without a large array of all chip weights.
        u = rng.random(ix.shape)
        if inverse is not None:
            left = inverse(a, ix, per, u)
        else:
            left = np.zeros_like(ix)
            right = np.full_like(ix, total - 1)
            for _ in range((total - 1).bit_length()):
                mid = (left + right) // 2
                mask = u < per[a[:, None], ix, mid]
                right = np.where(mask, mid, right)
                left = np.where(mask, left, mid + 1)
        valid = (np.diff(np.sort(left, axis=1), axis=1) > 0).all(1)
        j = np.flatnonzero(valid)
        vals = triples[left[j], ix[j]]
        good = stops(np.pad(vals, ((0, 0), (0, 48 - k))), t) == k
        vals = vals[good]
        j = j[good]
        mean = vals.mean(1)
        ss = ((vals - mean[:, None]) ** 2).sum(1)
        envelope = np.exp(-lam * k * (mean[:, None] - grid) ** 2).sum(1)
        prob = np.exp(lam * (ss - limit - 1e-8)) * bound / envelope
        if np.any(prob > 1 + 1e-9):
            raise ValueError('Invalid rejection envelope.')
        hit = j[rng.random(len(j)) < prob][: count - done]
        if len(hit):
            ids.append(left[hit])
            cols.append(blocks[jj[hit]])
            done += len(hit)
        proposals += size if done < count else int(hit[-1]) + 1
    prefix = np.vstack(ids)
    suffix = []
    for start in range(0, count, 5000):
        part = prefix[start : start + 5000]
        order = rng.random((len(part), total))
        np.put_along_axis(order, part, 2.0, 1)
        suffix.append(order.argsort(axis=1)[:, : 48 - k])
    boards = np.column_stack((prefix, np.vstack(suffix)))
    columns = np.tile(np.vstack(cols), (1, 4))
    if np.any(stops(triples[boards, columns], t) != k):
        raise ValueError('Unexpected stopping count.')
    return boards, columns, proposals
