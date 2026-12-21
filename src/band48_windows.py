"""Read all nine-of-ten windows and draw matched rare samples for sensitivity checks."""

from hashlib import file_digest
from itertools import combinations

import numpy as np

import order48_study as prior
from order48_study import base

EXTRA = tuple((start, j) for start in (0, 10) for j in range(1, 9))


def panels(path):
    import h5py

    with path.open("rb") as f:
        if file_digest(f, "sha256").hexdigest() != base.prev.AUTH_HASH:
            raise ValueError("Unexpected archive.")
    pairs = list(combinations(range(10), 2))
    index = [[i for i, pair in enumerate(pairs) if j not in pair] for j in range(10)]
    rows = []
    with h5py.File(path, "r") as file:
        seen = set()
        for parts in file["sram"].values():
            for chips in parts.values():
                count = 0
                for record in chips.values():
                    if "RTNV" not in record:
                        continue
                    raw = record["RTNV"]
                    if (
                        raw.shape != (20, 262144)
                        or raw.dtype.kind != "u"
                        or raw.dtype.itemsize != 2
                        or raw.id in seen
                    ):
                        raise ValueError("Duplicate or incomplete chip.")
                    seen.add(raw.id)
                    count += 1
                    packed = [int.from_bytes(r.tobytes(), "little") for r in raw[:]]
                    rows.append(
                        [
                            [100.0 * (packed[t + i] ^ packed[t + j]).bit_count() / (2**22) for i, j in pairs]
                            for t in (0, 10)
                        ]
                    )
                if count != 15:
                    raise ValueError("Incomplete part.")
    if len(rows) != 345:
        raise ValueError("Incomplete panel.")
    raw = np.array(rows)
    order = ((0, 0), (10, 9), (0, 9), (10, 0), *EXTRA)
    return np.stack([raw[:, t // 10, :][:, index[j]] for t, j in order])


def extra_cases(frames):
    for (start, j), p in zip(EXTRA, frames[4:], strict=True):
        yield (
            f"drop_{start + j + 1:02d}",
            "late" if start == 0 else "early",
            prior.prev.previous.compress(p),
        )


def shared_rare(frames, *, start=39008000, skip=()):
    """Re-use uniform permutations across targets. Check stop 36 only after failing 24."""
    scoring = {
        name: p[:, base.boot.TRIPLE_PAIRS].mean(2) for name, _, p in extra_cases(frames) if name not in skip
    }
    found = {key: [] for key in scoring}
    left = dict.fromkeys(scoring, 3000)
    tried = dict.fromkeys(scoring, 0)
    for b in range(500):
        if not any(left.values()):
            break
        a, c = base.prev.draw(345, start + b, 20000)
        for key, x in scoring.items():
            if not left[key]:
                continue
            z = x[a[:, :24], c[:, :24]]
            idx = np.flatnonzero(z.std(1, ddof=1) / np.sqrt(24) >= 0.2 - 1e-10)
            if len(idx):
                idx = idx[base.prev.stops(x[a[idx], c[idx]], 0.2) == 36][: left[key]]
            if len(idx):
                found[key].append((a[idx], c[idx]))
                left[key] -= len(idx)
            tried[key] += len(a) if left[key] else int(idx[-1]) + 1
    empty = np.empty((0, 48), dtype=np.int16)
    return {
        name: (
            np.vstack([empty] + [v[0] for v in items]),
            np.vstack([empty] + [v[1] for v in items]),
            tried[name],
        )
        for name, items in found.items()
    }
