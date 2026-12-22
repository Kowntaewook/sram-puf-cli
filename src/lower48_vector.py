"""Run the live contrast calculation over batches of paid measurements."""

import numpy as np
from numba import njit

from lower48_features import FIELDS, contrasts

kernel = njit(cache=True)(contrasts)


@njit(cache=True)
def assemble(sizes, groups, scores, noise, n, se):
    out = np.empty((len(se), len(FIELDS)))
    for i in range(len(se)):
        out[i, :] = kernel(sizes, groups[i], scores[i], noise[i], n, se[i])
    return out


def build(f, measured, full, picks, col, n, se):
    scores, groups = measured
    noise = np.column_stack((f.full_var[full], f.short_var[picks[:, n - 3 :], col]))
    return np.round(assemble(np.asarray(f.sizes), groups, scores, noise, n, se), 8)
