"""Reproduce the exploratory regression on three previously examined compositions."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from shift48_external import COEFFICIENTS, PREFIX
from shift48_mixture import observed
from strata48_replay import RARE, conditional, prev
from variance48_mixture import frames_after


def pilot(job):
    i, f, x = job
    ids, cols = prev.draw(len(f), 612900 + i, 24000)
    for t, n in PREFIX.items():
        ns = prev.stops(x[ids, cols], t)
        for k in (24, 36, 48):
            if (t, k) in RARE:
                b, c, _ = conditional(x, t, k, 6129000 + i * 10 + RARE.index((t, k)), 1500)
            else:
                b, c = ids[ns == k], cols[ns == k]
            y = f[b[:, :n]]
            z = x[b[:, :k], c[:, :k]]
            yield (i, t, k), y, z, f.mean(), (ns == k).mean()


def framesets(first, later):
    frames = [prev.prepare(y)[:2] for y in (first, later)]
    for name in ('original', 'thin_low', 'thin_high'):
        for frame, _ in frames_after(frames, np.zeros(len(first), int), name):
            yield frame


def equations(job):
    # Equal weight for both windows. Scale the three pilot scenarios separately.
    i = job[0]
    w = (1.0, 1.15, 2.6)[i // 2]
    dim = len(COEFFICIENTS)
    matrix = np.zeros((dim, dim))
    rhs = np.zeros(dim)
    for (_, t, k), y, z, m, a in pilot(job):
        _, terms = observed(y, z, t, k)
        f = np.column_stack(np.broadcast_arrays(*terms))
        bar = f.mean(0)
        # Combine stop-balanced and ordinary risks. Penalize squared conditional bias.
        weight = 0.5 + 1.5 * a
        matrix += w * (weight * (f.T @ f / len(f)) + 1.65 * np.outer(bar, bar))
        rhs += w * (weight + 1.65) * bar * m
        if k == 24:
            mu = np.zeros(dim)
        mu += a * bar
        # Penalize squared ordinary bias separately by frame, window and target.
        if k == 48:
            matrix += w * 4 * np.outer(mu, mu)
            rhs += w * 4 * mu * m
    return matrix, rhs


def fit(first, later, workers):
    jobs = [(i, *f) for i, f in enumerate(framesets(first, later))]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        out = list(pool.map(equations, jobs))
    matrix, rhs = zip(*out, strict=True)
    ridge = 0.0002 * np.eye(len(COEFFICIENTS))
    return np.linalg.solve(sum(matrix) + ridge, sum(rhs)).round(6)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    result = fit(first, later, args.workers)
    np.testing.assert_array_equal(result, COEFFICIENTS)
    print('Reproduced the external regression', len(result))
