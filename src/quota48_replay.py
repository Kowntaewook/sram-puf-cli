"""Parallel paths for the original schedule. The simple mean uses only paid current records."""

from math import sqrt
from statistics import fmean, stdev

import numpy as np

import lean48_batch
import lean48_design as design
import native48_draw as draws
from order48_study import base, cell, old

ORDINARY = 55007001
RARE = 56007001
DIRECT = 57007001


def conditional(x, i, *, fast=False):
    for j in range(len(draws.RARE)):
        yield draws.early(x, i, j, fast=fast, seed=RARE)
    yield from draws.direct(x, i, seed=DIRECT).values()


def simple(p, a, c, t, stop):
    n = base.PREFIX[t]
    # Every reserved board has nine records. Beyond the reservation only the
    # three observed pairs of the assigned triple are available.
    point = p.mean(1)[a[:, :n]]
    if stop > n:
        ix = a[:, n:stop]
        cols = np.asarray(base.boot.TRIPLE_PAIRS)[c[:, n:stop]]
        tail = p[ix[:, :, None], cols].mean(2)
        point = np.column_stack([point, tail])
    mean = point.mean(1)
    h = 1.96 * point.std(1, ddof=1) * sqrt(1 / point.shape[1] - 1 / len(p))
    v = point[0].tolist()
    if abs(fmean(v) - mean[0]) > 1e-10 or abs(h[0] - 1.96 * stdev(v) * sqrt(1 / len(v) - 1 / 345)) > 1e-10:
        raise ArithmeticError("Reference mismatch.")
    return np.column_stack([mean, np.maximum(0, mean - h), np.minimum(100, mean + h)])


def compare(i, p, refs, get):
    phase = "raw" if i < 20 else ("held" if i < 22 else "extra")
    scheme = design.scheme(i)
    profiles = lean48_batch.features(p)
    rows = []
    costs = []

    def evaluate(t, a, c, stop):
        d = lean48_batch.evaluate(p, a, c, t, scheme, profiles, refs, stop=stop)
        values = np.empty_like(d["obs"]["lean48"])
        for k in np.unique(d["ns"]):
            ix = d["ns"] == k
            values[ix] = simple(p, a[ix], c[ix], t, k)
        d["obs"]["simple"] = values
        if stop is None:
            costs.append(old.invoice(d, t, phase, design.NAMES[i]))
        for k in ("all", 48) if stop is None else (stop,):
            for m in ("lean48", "simple"):
                r = cell(d, m, k, phase=phase, scenario=design.NAMES[i], target=t)
                if r["trials"] < 3000:
                    raise ValueError("Insufficient original sample.")
                rows.append(r)

    a, c = draws.prev.draw(345, ORDINARY + i, 20000)
    for t in base.TARGETS:
        evaluate(t, a, c, None)
    x = p[:, base.boot.TRIPLE_PAIRS].mean(2)
    for (t, k), (a, c, _) in zip(draws.RARE + draws.EXTRA, get(x, i), strict=True):
        if len(a) != 3000:
            raise ValueError("Wrong original stratum.")
        evaluate(t, a, c, k)
    return rows, costs
