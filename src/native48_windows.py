"""Existing recording windows and two combinations held back from development."""

from hashlib import file_digest

import numpy as np

import band48_windows as prior
from band48_rare import conditional
from order48_study import NAMES, base, prev

EXTRA = ((0, *range(10, 18)), (*range(1, 9), 19))
LABELS = (*NAMES, *[f"drop_{t + j + 1:02d}" for t, j in prior.EXTRA], "first_with_late", "early_with_last")


def scheme(i):
    return "late" if i in (0, 2, 21) or 4 <= i < 12 else "early"


def held(path, *, windows=EXTRA):
    import h5py

    with path.open("rb") as f:
        if file_digest(f, "sha256").hexdigest() != base.prev.AUTH_HASH:
            raise ValueError("Unexpected source hash.")
    frames = [[] for _ in windows]
    with h5py.File(path, "r") as mat:
        seen = set()
        for parts in mat["sram"].values():
            for chips in parts.values():
                for record in chips.values():
                    if "RTNV" not in record:
                        continue
                    obj = record["RTNV"]
                    if obj.id in seen or obj.shape != (20, 262144):
                        raise ValueError("Invalid board.")
                    seen.add(obj.id)
                    data = obj[:]
                    for rows, idx in zip(frames, windows, strict=True):
                        rows.append(base.prev.differences(data[list(idx)]))
    if len(seen) != 345:
        raise ValueError("Invalid frame.")
    return np.asarray(frames)


def compressed_draws(frames):
    draws = prior.shared_rare(frames[:20], start=47008000, skip=("drop_17",))
    for i in range(4):
        p = prev.previous.compress(frames[i])
        draws[LABELS[i]] = prev.previous.rare(p, 48008000 + 1000 * i)
    draws["drop_17"] = conditional(prev.previous.compress(frames[17]), 49007001)
    return draws
