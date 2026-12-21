"""Array counterpart of drift48 for replay. All scores are percentages."""

import numpy as np

import drift48 as rule


def diagnostics(y):
    n = y.shape[1]
    delta = y - y.mean(1, keepdims=True)
    sq = delta**2
    ss = sq.sum(1)
    se = np.sqrt(ss / (n * (n - 1)))
    # Recenter the remaining n-1 values after removing the largest squared deviation.
    core_ss = np.maximum(0.0, ss - n / (n - 1) * sq.max(1))
    core = np.sqrt(core_ss / ((n - 1) * (n - 2)))
    near = (abs(se - rule.LIMIT) < 1e-11) | (abs(core - rule.CORE) < 1e-11)
    near |= abs(core * np.sqrt((n - 1) / 11) - 0.2) < 1e-11
    for j in np.flatnonzero(near):
        se[j], core[j] = rule.diagnostics(y[j].tolist())
    return se, core


def select(y, total, previous, *, initial=False):
    se, core = diagnostics(y)
    switched = rule.choose(se, core, y.shape[1], initial=initial)
    fpc = se * np.sqrt(1 - y.shape[1] / total)
    h = np.maximum(rule.FLOOR, rule.SCALE * fpc)
    mean = y.mean(1)
    p, mid, old_h = previous
    point = np.where(switched, mean, p)
    left = np.where(switched, np.maximum(0.0, mean - h), mid - old_h)
    right = np.where(switched, np.minimum(100.0, mean + h), mid + old_h)
    if not initial:
        constant = np.ptp(y, axis=1) <= rule.EPS
        a, b = rule.singleton_bounds(mean, total)
        left = np.where(constant, np.minimum(left, a), left)
        right = np.where(constant, np.maximum(right, b), right)
    return np.column_stack((point, left, right)), switched, fpc
