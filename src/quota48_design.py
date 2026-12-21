"""Allocation uses dispersion of the four development windows only. Never fits a score level."""

from math import ceil

import numpy as np

from boot import TRIPLE_PAIRS

SIZES = (15,) * 8 + (90,) + (15,) * 5 + (60,)
PREFIX = {0.2: 36, 0.3: 30, 0.4: 24, 0.5: 24}
CONFIGS = tuple(sorted({(n, max(n, k)) for n in PREFIX.values() for k in (24, 36, 48)}))


def disperse(frames):
    cuts = np.cumsum(SIZES)[:-1]
    y = frames.mean(2)
    z = frames[:, :, TRIPLE_PAIRS].mean(3)
    s = np.array([np.var(a, axis=1, ddof=1) for a in np.split(y, cuts, axis=1)]).T
    w = np.array([a.var(2).mean(1) for a in np.split(z, cuts, axis=1)]).T
    return s, w


def allocate(s, w, n, b):
    # Each group must have positive support even if all three pilots belonged to it.
    states = {(0, 0): (0.0, ())}
    for size, sv, wv in zip(SIZES, s, w, strict=True):
        next_states = {}
        for (a, c), (cost, choices) in states.items():
            for full in range(min(n - 3 - a, size - 3) + 1):
                for short in range(min(b - n - c, size - 3 - full) + 1):
                    q = full + short
                    if not q:
                        continue
                    v = size**2 * ((1 / q - 1 / size) * sv + short * wv / q**2)
                    k = (a + full, c + short)
                    candidate = cost + v, choices + ((full, short),)
                    if k not in next_states or candidate < next_states[k]:
                        next_states[k] = candidate
        states = next_states
    return states[n - 3, b - n][1]


def compute(frames):
    if frames.shape != (4, 345, 36):
        raise ValueError("Use exactly four development windows.")
    s, w = disperse(frames)
    size = np.asarray(SIZES)
    for n, b in CONFIGS:
        plan = allocate(s.mean(0), w.mean(0), n, b)
        full, short = np.array(plan).T
        q = full + short
        sd = np.sqrt(np.sum(size**2 * ((1 / q - 1 / size) * s + short * w / q**2), axis=1)) / 345
        yield (n, b), plan, sd


def plans(frames):
    for (n, b), counts, sd in compute(frames):
        row = {"reserved": n, "paid": b, "radius_pp": ceil(2.25 * max(sd) * 100) / 100}
        for i, (full, short) in enumerate(counts):
            row[f"full{i}"] = full
            row[f"short{i}"] = short
        yield row


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    import lean48_design
    import quota48
    from order48_study import prev

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    frames = lean48_design.windows.prior.panels(parser.parse_args().auth)
    prev.write("plans", list(plans(frames[:4])), folder=quota48.OUT)
