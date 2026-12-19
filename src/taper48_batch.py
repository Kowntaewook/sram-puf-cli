"""Paired benchmark methods on the same reached observations."""

import numpy as np

from joint48_mixture import extra as controls
from taper48_external import BOUNDARIES, ROLLBACK, features, parameters


def design(y, z, t, k, p, b):
    obs = np.column_stack((y, z[:, y.shape[1] :]))
    paired = min(k, y.shape[1])
    diff = z[:, :paired] - y[:, :paired]
    avg = obs.mean(1)
    terms = features(
        p,
        b,
        avg,
        obs.std(1),
        [(obs < c).mean(1) for c in BOUNDARIES],
        [(y < c).mean(1) for c in (3, 6, 9)],
        np.maximum(0, y - 9).mean(1),
        obs[:, 24:].mean(1) if obs.shape[1] > 24 else avg,
        diff.mean(1),
        np.sqrt((diff**2).mean(1)),
    )
    return np.column_stack(np.broadcast_arrays(*terms, *more(obs, y, z)))


def more(obs, y, z):
    low = (obs < 1).mean(1)
    mid = ((obs >= 1) & (obs < 3)).mean(1)
    top = ((obs >= 6) & (obs < 9)).mean(1)
    hi = (y >= 9).mean(1)
    l = (y < 1).mean(1)
    m = ((y >= 1) & (y < 3)).mean(1)
    h = ((y >= 6) & (y < 9)).mean(1)
    return [
        l,
        low * hi,
        mid * hi,
        top * hi,
        hi * hi,
        hi * l,
        hi * m,
        hi * h,
        *((y < c).mean(1) for c in (2.2, 2.4, 2.6, 2.8, 3.2, 3.4, 3.6, 3.8, 4.5, 5.5, 6.5, 7.5, 8.5, 10, 11)),
        *(np.maximum(0, y - c).mean(1) for c in (2, 3, 4, 5, 6, 7, 8, 10, 11)),
        y.max(1),
        z.max(1),
        y.std(1),
        z.std(1),
        z.mean(1) - y.mean(1),
        (y < 0.01).mean(1),
        (y < 0.05).mean(1),
        (y < 0.1).mean(1),
        (z < 1).mean(1),
        (z < 3).mean(1),
        *((obs < c).mean(1) for c in (1.5, 2.25, 2.75, 3.25, 3.75, 4.5, 5.5, 6.5, 7.5, 8.5)),
        l * l,
        h * h,
        m * m,
        l * m,
        l * h,
        m * h,
    ]


METHODS = ("partial", "tilt_free", "stable", "joint", "rollback", "width_only", "point_only", "taper")


def extra(y, z, total, t, k):
    old = {r[0]: r for r in controls(y, z, total, t, k)}
    for m in METHODS[:4]:
        yield old[m]
    _, point, _, wide = old["joint"]
    stable = old["stable"][1]
    rollback = stable if (t, k) in ROLLBACK else point
    h, beta = parameters()[t, k]
    new = np.clip(point + design(y, z, t, k, point, stable) @ beta, 0.0, 100.0)
    narrow = np.full(len(y), h)
    yield "rollback", rollback, rollback, wide
    yield "width_only", point, point, narrow
    yield "point_only", new, new, wide
    yield "taper", new, new, narrow
