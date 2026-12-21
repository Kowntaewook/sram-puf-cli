"""Calibrate on uniform subsets of just one historical frame."""

import argparse
from pathlib import Path

import numpy as np

import align48_fit as align
import order48 as rule

base = align.prev.base
PENALTY = 0.01


def panels(path):
    """Return the two source windows and two disjoint-from-source shifted tests."""
    from hashlib import file_digest

    import h5py

    with path.open("rb") as f:
        if file_digest(f, "sha256").hexdigest() != base.prev.AUTH_HASH:
            raise ValueError("Unexpected measurement archive.")
    frames = [[], [], [], []]
    with h5py.File(path, "r") as file:
        seen = set()
        for parts in file["sram"].values():
            for chips in parts.values():
                count = 0
                for record in chips.values():
                    if "RTNV" not in record:
                        continue
                    count += 1
                    raw = record["RTNV"]
                    if raw.shape != (20, 262144) or raw.id in seen:
                        raise ValueError("Duplicate or incomplete chip.")
                    seen.add(raw.id)
                    a = raw[:]
                    for first, rows in zip((1, 10, 0, 11), frames, strict=True):
                        rows.append(base.prev.differences(a[first : first + 9]))
                if count != 15:
                    raise ValueError("Incomplete part.")
        if len(seen) != 345:
            raise ValueError("Unexpected panel size.")
    return [np.stack(rows) for rows in frames]


def scores(pairs):
    return np.column_stack([pairs.mean(1), pairs.min(1), pairs.max(1)])


def descriptors(board, ids):
    return np.sort(board.T[:, ids], axis=2).transpose(1, 0, 2).reshape(len(ids), -1)


def rank_fit(cov, expected):
    """Weights sum to one and their unguarded uniform-subset bias is zero."""
    h = cov + np.eye(len(expected)) * PENALTY
    a = np.vstack([np.ones(len(expected)), expected])
    u = np.linalg.solve(h, a.T)
    w = u @ np.linalg.solve(a @ u, [1.0, 0.0])
    if not np.isfinite(w).all() or abs(w.sum() - 1) > 1e-10 or abs(w @ expected) > 1e-10:
        raise ValueError("Invalid linear constraints.")
    return w


def fit_one(pairs, scheme):
    if scheme not in rule.SCHEMES or pairs.shape != (345, 36):
        raise ValueError("Unexpected training frame.")
    board = scores(pairs)
    truth = board[:, 0].mean()
    rows = []
    for n in (34, 35, 36):
        expected = np.concatenate([align.expected_ranks(v, n, range(n)) + v.mean() - truth for v in board.T])
        h = np.zeros((3 * n, 3 * n))
        for seed in align.DEV:
            ids, _ = base.prev.draw(len(board), seed, 20000)
            x = descriptors(board, ids[:, :n]) - truth
            h += x.T @ x
        h /= 20000 * len(align.DEV)
        for method, d in (("order48", 3 * n), ("means_only", n)):
            w = rank_fit(h[:d, :d], expected[:d])
            rows.extend(
                {"scheme": scheme, "method": method, "size": n, "index": j, "weight": v}
                for j, v in enumerate(w)
            )
    return rows


def fit(frames):
    # A model never receives both frames. No conditional draws are used.
    return [
        r
        for i, scheme in enumerate(rule.SCHEMES)
        for r in fit_one(align.prev.previous.compress(frames[i]), scheme)
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    align.prev.write("weights", fit(base.prev.authentimem(args.auth)[1:]), folder=rule.OUT)
