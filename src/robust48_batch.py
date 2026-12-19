"""Batch version of the score correction, including the matched exclusions."""

import numpy as np

from margin48_external import parameters as intervals
from natural48_batch import predictions as previous
from robust48_design import COMPARED, METHODS
from robust48_external import CUTS, KNOTS, correction, damp, parameters, terms

ZERO = (np.zeros(22), np.zeros(3), np.zeros(3))


def observations(y, z):
    obs = np.column_stack((y, z[:, y.shape[1] :]))
    return (
        [(obs < c).mean(1) for c in CUTS],
        [np.maximum(0, obs - c).mean(1) for c in KNOTS],
        obs.mean(1),
        obs.std(1),
    )


def predictions(y, z, total, t, k, fold=None, *, omitted=None, followup=False):
    bank = previous(y, z, total, t, k, {"zero": ZERO, **(fold or {})})
    obs = observations(y, z)
    off = intervals()[t, k][0]
    methods = list(METHODS)

    def add(name, value):
        point = np.clip(value, 0, 100)
        bank[name] = point, point + off, bank["natural"][2]

    for s in ("", *(fold or {})):
        suffix = "_" + s if s else ""
        natural = bank["natural" + suffix][0]
        damped = damp(natural, bank["natural_zero"][0], t, k, followup)
        x = terms(natural, *obs)
        if followup:
            key = (s, omitted) if s else ("full", "none")
            first = damp(natural, bank["natural_zero"][0], t, k, False)
            add("first" + suffix, first + correction(t, k, x, parameters(False)[key]))
            methods.append("first" + suffix)
        delta = correction(t, k, x, parameters(followup)["full", "none"])
        add("robust" + suffix, damped + delta)
        if s:
            methods.extend(m + suffix for m in COMPARED)
            add("nested" + suffix, damped + correction(t, k, x, parameters(followup)[s, omitted]))
            methods.append("nested" + suffix)
        else:
            add("damped", damped)
            add("shape", natural + delta)
    return {m: bank[m] for m in methods}
