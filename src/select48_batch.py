"""Evaluate an automatic or fixed choice on the same reached observations."""

import numpy as np

from margin48_batch import inputs
from select48_design import DEFER
from select48_external import decision, prior

METHODS = ("partial", "joint", "stable", "taper", "never", "defer40", "defer", "margin", "select")
REFERENCES = ("taper", "defer", "margin")


def predictions(y, z, total, t, k):
    x, b = inputs(y, z, total, t, k)
    taper = b["taper"][0]
    offset, r, _, u = prior.parameters()[t, k]
    margin = np.clip(taper + x @ u, 0.0, 100.0)
    apply = decision(t, k, taper, margin, b["joint"][0], b["stable"][0], x.T)
    choices = {
        "never": False,
        "defer40": (t, k) != (0.4, 36),
        "defer": (t, k) not in DEFER,
        "margin": True,
        "select": apply,
    }
    h = np.full(len(y), r)
    for m, mask in choices.items():
        point = np.where(mask, margin, taper)
        b[m] = point, point + offset, h
    return {m: b[m] for m in METHODS}, apply
