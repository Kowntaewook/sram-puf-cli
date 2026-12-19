"""Full fits and separate out-of-composition predictions on matched allocations."""

import csv
from functools import cache

import numpy as np

from margin48_batch import inputs
from select48_external import decision, prior
from shrink48_design import CELLS, COHORTS, OUT
from shrink48_external import anchor, parameters, residual

METHODS = ("partial", "taper", "margin", "select", "anchor", "shrink")
REFERENCES = ("taper", "margin", "select", "anchor")
REFITS = ("select_refit", "shrink_refit")


@cache
def refits():
    result = {}
    with (OUT / "refits.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["omitted"], float(row["target"]), int(row["stop"])
            w = np.array([float(row[f"w{i}"]) for i in range(25)])
            if key in result or not np.isfinite(w).all():
                raise ValueError("Invalid refit.")
            result[key] = w[:22], w[22:]
    if set(result) != {(name, t, k) for name in COHORTS["known"] for t, k in CELLS}:
        raise ValueError("Missing refits.")
    return result


def predictions(y, z, total, t, k, fold=None):
    x, b = inputs(y, z, total, t, k)
    taper, joint, stable = (b[m][0] for m in ("taper", "joint", "stable"))
    off, r, _, u = prior.parameters()[t, k]
    margin = np.clip(taper + x @ u, 0, 100)
    args = taper, margin, joint, stable
    apply = decision(t, k, *args, x.T)
    base = anchor(t, k, *args, x[:, 5] + 0.3, x[:, 6] + 0.2)
    h = np.full(len(y), r)

    def add(name, value):
        point = np.clip(value, 0, 100)
        b[name] = point, point + off, h

    add("margin", margin)
    add("select", np.where(apply, margin, taper))
    add("anchor", base)
    add("shrink", base + residual(parameters()[t, k], *args))
    if fold is not None:
        # The fold ID routes only the evaluation controls. No live prediction sees it.
        old, new = fold
        d = margin - taper
        features = np.column_stack(
            [taper, taper - joint, taper - stable, x[:, 4:10], x[:, 21:24], x[:, 33:], d]
        )
        use = old[0] + np.sign(d) * (old[1] + features @ old[2:]) > 0
        add("select_refit", np.where(use, margin, taper))
        add("shrink_refit", base + residual(new, *args))
    return {m: b[m] for m in (METHODS + REFITS if fold is not None else METHODS)}
