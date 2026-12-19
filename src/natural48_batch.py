"""Score both frozen controls, one constant shift, two ablations and the full correction."""

import numpy as np

import pool48_batch as previous
from natural48_design import COMPARED, METHODS
from natural48_external import adjust


def predictions(y, z, total, t, k, fold=None):
    bank = previous.predictions(y, z, total, t, k, fold, guard=True)
    obs = np.column_stack([y, z[:, y.shape[1] :]])
    middle = ((obs >= 1) & (obs < 3)).mean(1)
    upper = ((obs >= 6) & (obs < 9)).mean(1)
    tail = (obs >= 9).mean(1)
    offset = previous.prior.parameters()[t, k][0]
    methods = list(METHODS)

    def add(name, value):
        point = np.clip(value, 0, 100)
        bank[name] = point, point + offset, bank["guard"][2]

    for suffix in ("", *("_" + s for s in (fold or {}))):
        g = bank["guard" + suffix][0]
        s = bank["shrink" + suffix][0]
        add("natural" + suffix, adjust(t, k, s, g, middle, upper, tail))
        if suffix:
            methods.extend(m + suffix for m in COMPARED)
    add("offset", bank["guard"][0] + (0.005 if k == 48 else 0))
    bank["early"] = bank["guard" if k == 48 else "natural"]
    bank["late"] = bank["natural" if k == 48 else "guard"]
    return {m: bank[m] for m in methods}
