"""Design-based external estimates and separate working intervals by actual stop."""

from itertools import permutations
from math import fsum, sqrt
from statistics import fmean, stdev

import center48
import relative
from strata48_method import PREFIX, summarize


def adjustment(sd, n, total, t, k, inventory):
    """A scale and asymmetric displacement developed on the two known RTNV windows."""
    d = max(0.0, 2.85 - t * sqrt(k)) if k < 48 else 0.0
    share = min(k, n) / n
    offset = 0.375 * share**2 * d
    if inventory:
        multiplier, penalty = (1.75 if k == 48 else 1.85), 0.63
    else:
        multiplier, penalty = (2.05 if k == 48 else 2.28), 0.80
    half = multiplier * (2.1 + 0.25 * sd) * sqrt(1 / n - 1 / total) + penalty * share**2 * d**1.5
    return offset, half


def permutation_change(z, t, k):
    """Average over exchangeable 12-slot blocks that keep both stopping decisions."""
    n = PREFIX[t]
    if k <= n:
        return 0.0
    blocks = [z[j : j + 12] for j in range(0, k, 12)]
    values = []
    for order in permutations(blocks):
        scores = [score for block in order for score in block]
        if relative.observe(scores, t).boards == k:
            values.append(fmean(scores[:n]))
    return fmean(values) - fmean(z[:n])


def inventory_change(y, labels, sizes):
    """Finite-frame residual estimator. Each group prediction leaves out the tested chip."""
    total = sum(sizes.values())
    changes = []
    for i, group in enumerate(labels):
        others = [(g, v) for j, (g, v) in enumerate(zip(labels, y, strict=True)) if i != j]
        center = fmean(v for g, v in others)

        def fit(h, others=others, center=center):
            obs = [v for g, v in others if g == h]
            return (fsum(obs) + 0.5 * center) / (len(obs) + 0.5)

        pred = {h: fit(h) for h in sizes}
        # Subtract the prediction on i from the predicted frame mean for all
        # unsampled units. Given the other n-1 chips, this has expectation zero.
        changes.append(fsum((sizes[h] - labels.count(h)) * (pred[h] - pred[group]) for h in sizes) / total)
    return fmean(changes)


def compact(half, stop):
    return half * (0.875 if stop < 48 else 0.925)


def adaptive(half, t, k):
    """Reduce shrinkage when an early stop selects an unusually homogeneous sample."""
    if k == 48:
        return 0.90 * half
    deficit = min(1.0, max(0.0, 2.85 - t * sqrt(k)) / 1.6)
    exposure = min(1.0, k / PREFIX[t])
    return (0.80 + 0.18 * deficit * exposure**3) * half


def calculate(data, total, target, stop, width='base'):
    if width not in ('base', 'compact', 'adaptive'):
        raise ValueError('Unknown inventory width.')
    if not isinstance(data, dict):
        raise ValueError('Expected a JSON object.')
    data = data.copy()
    info = data.pop('inventory', None)
    out = center48.calculate(data, total, target, stop)
    rows = data['prefix']
    y = [fmean(row['pairs_pct']) for row in rows]

    def score(row):
        col = center48.rule.boot.INDEX[tuple(sorted(i - 1 for i in row['triple']))]
        return fmean(row['pairs_pct'][j] for j in center48.rule.boot.TRIPLE_PAIRS[col])

    z = [score(r) for r in rows] + data['continuation_pct']
    delta = permutation_change(z, target, stop)
    center = fmean(y) + delta
    if info is not None:
        if not isinstance(info, dict) or set(info) != {'labels', 'sizes'}:
            raise ValueError('Provide inventory.labels and inventory.sizes.')
        sizes, labels = info['sizes'], info['labels']
        if (
            not isinstance(sizes, dict)
            or not isinstance(labels, list)
            or len(labels) != len(y)
            or any(type(x) != int or x <= 0 for x in sizes.values())
            or sum(sizes.values()) != total
            or any(not isinstance(h, str) or h not in sizes for h in labels)
            or any(labels.count(h) > sizes[h] for h in sizes)
        ):
            raise ValueError('Invalid inventory or mismatched prefix labels.')
        center = fmean(y) + 0.5 * delta + inventory_change(y, labels, sizes)
    shift, half = adjustment(stdev(y), len(y), total, target, stop, info is not None)
    if width != 'base':
        if info is None:
            raise ValueError('Tighter intervals require a known inventory.')
        half = compact(half, stop) if width == 'compact' else adaptive(half, target, stop)
    mid = center + shift
    out.update(
        summarize(center, mid - half, mid + half),
        method=width if width != 'base' else 'inventory' if info is not None else 'blocks',
        conditional_center_pct=mid,
        interval_shift_pp=shift,
        permutation_change_pp=delta,
    )
    return out
