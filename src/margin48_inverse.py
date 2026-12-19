"""Optional compiled inverse lookup. RNG, proposals and exact rejection stay in Python."""

import ctypes
import subprocess
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


@cache
def build():
    with TemporaryDirectory() as folder:
        library = Path(folder) / "inverse.so"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(library),
            ],
            check=True,
        )
        lookup = ctypes.CDLL(str(library)).unique_proposals
    lookup.argtypes = [
        np.ctypeslib.ndpointer(dtype=t, flags="C_CONTIGUOUS")
        for t in (np.int64, np.int16, np.float64, np.float64, np.int16)
    ] + [ctypes.c_int] * 4
    lookup.restype = None
    return lookup


def invert(a, ix, per, u):
    groups, slots, total = per.shape
    n, k = ix.shape
    if (
        a.shape != (n,)
        or u.shape != ix.shape
        or total > 32767
        or a.min() < 0
        or a.max() >= groups
        or ix.min() < 0
        or ix.max() >= slots
    ):
        raise ValueError("Invalid proposal dimensions.")
    out = np.zeros_like(ix, order="C", dtype=np.int16)
    build()(
        np.ascontiguousarray(a, dtype=np.int64),
        np.ascontiguousarray(ix, dtype=np.int16),
        np.ascontiguousarray(per),
        np.ascontiguousarray(u),
        out,
        n,
        k,
        total,
        slots,
    )
    return out
