"""Shared score features on ordinary and conditional allocations."""

import numpy as np

from taper48_batch import extra


def design(y, z, t, k, points):
    joint, base, stable = (points[m][0] for m in ("joint", "taper", "stable"))
    obs = np.column_stack((y, z[:, y.shape[1] :]))
    low = (obs < 1).mean(1)
    mid = ((obs >= 1) & (obs < 3)).mean(1)
    high = ((obs >= 6) & (obs < 9)).mean(1)
    rare = (obs >= 9).mean(1)
    gap = base - joint
    return np.column_stack(
        (
            np.ones(len(y)),
            gap,
            stable - joint,
            base - 3.7,
            low - 0.2,
            mid - 0.3,
            high - 0.2,
            rare,
            obs.std(1) - 2.8,
            obs.mean(1) - 3.7,
            abs(gap),
            abs(low - 0.2),
            gap * low,
            gap * mid,
            gap * high,
            low**2,
            mid**2,
            high**2,
            low * mid,
            low * high,
            mid * high,
            (y >= 9).mean(1),
            y.std(1) - 2.8,
            y.mean(1) - 3.7,
            *[(y < c).mean(1) for c in (2, 2.5, 3, 3.5, 4, 5, 6, 7, 8)],
            np.maximum(0, y - 9).mean(1),
            y.max(1),
            z.mean(1) - y.mean(1),
            (y < 1).mean(1),
            (z < 1).mean(1),
            (z < 3).mean(1),
            z.std(1),
        )
    )


def inputs(y, z, total, t, k):
    bank = {m: (v, mid, h) for m, v, mid, h in extra(y, z, total, t, k)}
    return design(y, z, t, k, bank), bank


METHODS = (
    "partial",
    "tilt_free",
    "stable",
    "joint",
    "taper",
    "rollback",
    "point_only",
    "centered",
    "width_only",
    "margin",
)


def predictions(y, z, total, t, k):
    from margin48_external import parameters
    from margin48_groups import RISK

    x, b = inputs(y, z, total, t, k)
    point, _, h = b["taper"]
    offset, r, symmetric, u = parameters()[t, k]
    pred = np.clip(point + x @ u, 0.0, 100.0)
    rb = b["joint"][0] if (t, k) in RISK else point
    b.update(
        rollback=(rb, rb, h),
        point_only=(pred, pred, h),
        centered=(pred, pred, np.full(len(y), symmetric)),
        width_only=(point, point + offset, np.full(len(y), r)),
        margin=(pred, pred + offset, np.full(len(y), r)),
    )
    return {m: b[m] for m in METHODS}
