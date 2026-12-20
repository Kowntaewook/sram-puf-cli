"""Vectorized scoring with frozen estimates under each omission."""

import numpy as np

from range48_external import CAP, CUTS, TRIM, features, parameters
from robust48_batch import predictions as previous


def observed(y, z):
    obs = np.column_stack((y, z[:, y.shape[1] :]))
    l, m, h, u = [(y < c).mean(1) for c in (1, 3, 6, 9)]
    return (
        [(obs < c).mean(1) for c in CUTS],
        obs.mean(1),
        obs.std(1),
        np.maximum(obs - 9, 0).mean(1),
        (l - 0.22, m - l - 0.26, u - h - 0.20, 1 - u - 0.025, (u == 1) * 1.0),
    )


def positive(x):
    return np.maximum(x, 0)


def predictions(y, z, total, t, k, fold=None, *, omitted=None):
    controls = previous(y, z, total, t, k, fold, omitted=omitted, followup=True)
    data = observed(y, z) if (t, k) in TRIM else None
    bank = {}
    for scheme in ("", *(fold or {})):
        suf = "_" + scheme if scheme else ""
        for control in ("guard", "natural"):
            bank[control + suf] = controls[control + suf]
        # Historical nested is the baseline after refitting the upstream shape.
        base, mid, h = controls["nested" + suf if scheme else "robust"]
        bank["robust" + suf] = base, mid, h
        new = raw = base
        if data is not None:
            key = (scheme, omitted) if scheme else ("full", "none")
            w = parameters()[*key, t, k]
            x = features(base, data, positive)
            delta = sum(a * b for a, b in zip(x, w, strict=True))
            raw = np.clip(base + delta, 0, 100)
            new = np.clip(base + np.clip(delta, -CAP, CAP), 0, 100)
        radius = h - TRIM.get((t, k), 0.0)
        bank["range" + suf] = new, mid, radius
        if not scheme:
            bank["uncapped"] = raw, mid, h
            bank["point_only"] = new, mid, h
            bank["width_only"] = base, mid, radius
            bank["recentered"] = new, mid + (new - base), radius
    return bank
