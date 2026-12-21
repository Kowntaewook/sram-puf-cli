"""New paired assignments. Hold out the source records used by each window."""

import numpy as np

import native48_draw as draw
import native48_windows as windows

ADDED = ((0, *range(3, 10), 19), (1, *range(3, 10), 19))
NAMES = (*windows.LABELS, "first_with_last", "second_with_last")
ORDINARY = 51007001
RARE = 52007001
DIRECT = 53007001


def scheme(i):
    return windows.scheme(i) if i < 22 else "late"


def frames(path):
    return np.concatenate([windows.prior.panels(path), windows.held(path, windows=windows.EXTRA + ADDED)])


def conditional(x, i, *, fast=False):
    for j in range(len(draw.RARE)):
        yield draw.early(x, i, j, fast=fast, seed=RARE)
    yield from draw.direct(x, i, seed=DIRECT).values()
