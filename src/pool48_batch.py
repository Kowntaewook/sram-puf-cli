"""Full fits and separate out-of-composition predictions on matched allocations."""

import csv
from functools import cache

import numpy as np

from margin48_batch import inputs
from pool48_design import CELLS, COHORTS, OUT
from pool48_external import adjustment, guarded, parameters
from select48_external import decision, prior
from shrink48_external import anchor, residual
from shrink48_external import parameters as previous

METHODS = ("partial", "taper", "margin", "select", "shrink", "fixed", "pool")
REFERENCES = ("taper", "select", "shrink", "fixed")
SCHEMES = ("refit", "double")
CONTROLS = ("select", "shrink", "pool")


def schemes(name):
    if name not in COHORTS["known"]:
        return ()
    return SCHEMES[:1] if name == "middle20" else SCHEMES


@cache
def refits():
    result = {}
    with (OUT / "refits.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["scheme"], row["omitted"], float(row["target"]), int(row["stop"])
            w = np.array([float(row[f"w{i}"]) for i in range(28)])
            if key in result or not np.isfinite(w).all():
                raise ValueError("Invalid refit.")
            result[key] = w[:22], w[22:25], w[25:]
    if set(result) != {(s, name, t, k) for name in COHORTS["known"] for s in schemes(name) for t, k in CELLS}:
        raise ValueError("Missing refits.")
    return result


def predictions(y, z, total, t, k, fold=None, guard=False):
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
    fixed = base + adjustment(t, k, taper, *x[:, 4:8].T, x[:, 9])
    add("fixed", fixed)
    add("pool", fixed + residual(parameters()[t, k], *args))
    add("shrink", base + residual(previous()[t, k], *args))
    methods = list(METHODS)
    for scheme, (old, shrink, new) in (fold or {}).items():
        # The fold ID routes only the evaluation controls. No live prediction sees it.
        d = margin - taper
        features = np.column_stack(
            [taper, taper - joint, taper - stable, x[:, 4:10], x[:, 21:24], x[:, 33:], d]
        )
        use = old[0] + np.sign(d) * (old[1] + features @ old[2:]) > 0
        add("select_" + scheme, np.where(use, margin, taper))
        add("shrink_" + scheme, base + residual(shrink, *args))
        add("pool_" + scheme, fixed + residual(new, *args))
        methods.extend(m + "_" + scheme for m in CONTROLS)
    if guard:
        for suffix in ("", *("_" + s for s in (fold or {}))):
            add("guard" + suffix, guarded(t, k, taper, b["shrink" + suffix][0], b["pool" + suffix][0]))
            methods.append("guard" + suffix)
    return {m: b[m] for m in methods}
