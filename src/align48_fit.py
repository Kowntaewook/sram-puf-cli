"""Fit and freeze the two conditional corrections on previous assignments only."""

import argparse
from math import comb
from pathlib import Path

import numpy as np

import align48 as rule
import selective48_study as prev

DEV = tuple(prev.SEEDS.values())
SCHEMES = {"both": (0, 1), "early": (0,), "late": (1,)}
T = 0.2


def design(y, z, route, k):
    if y.shape[1] != 36 or z.shape != (len(y), k) or k not in (24, 36):
        raise ValueError("Use only the paid panel and the observed prefix.")
    a = np.sort(y, axis=1)
    l = a[:, 1] - a[:, 0]
    r = a[:, -1] - a[:, -2]
    ok = route.copy()
    if k == 36:
        ok |= y.std(axis=1, ddof=1) / 6 < rule.prior.HISTORY_SE - rule.EPS
    use = (
        ok
        & (a[:, -4] - a[:, 3] >= rule.SPREAD - rule.EPS)
        & (np.minimum(l, r) <= 0.05 + rule.EPS)
        & (abs(l - r) > rule.EPS)
    )
    sign = np.where(l < r, 1.0, -1.0)
    mu = y.mean(1)
    d = z - y[:, :k]
    ranks = np.where(sign[:, None] > 0, a[:, rule.RANKS], a[:, ::-1][:, rule.RANKS]) - mu[:, None]
    x = np.column_stack([ranks, np.where(sign > 0, z.max(1), z.min(1)) - mu, sign * np.max(abs(d), axis=1)])
    if k == 24:
        x[:, -2:] = 0.0
    return use, x


def apply(old, y, design, w):
    active, x = design
    out = old.copy()
    proposal = y.mean(1) + x @ w
    out[active, 0] = np.clip(proposal[active], old[active, 1], old[active, 2])
    return out, active & (out[:, 0] != proposal)


def expected_ranks(frame, n=36, ranks=rule.RANKS):
    """Exact expectations of centered order statistics for a uniform subset."""
    y = np.sort(frame)
    total = comb(len(y), n)
    return np.array(
        [
            sum(
                (v - y.mean()) * comb(j, r) * comb(len(y) - 1 - j, n - 1 - r) / total for j, v in enumerate(y)
            )
            for r in ranks
        ]
    )


def control(y, frame):
    # Sum the known expectation minus this block's unconditioned proxy.
    # Subtract this proxy on ALL ordinary draws, including those that reached 36.
    mu = y.mean(1)
    x = np.sort(y, axis=1)[:, rule.RANKS] - mu[:, None]
    delta = len(y) * expected_ranks(frame) - x.sum(0)
    return np.r_[delta, 0.0, 0.0, (mu - frame.mean()).sum()]


def training(pairs, i, seed, k, draw):
    x = pairs[:, prev.base.boot.TRIPLE_PAIRS].mean(2)
    if k == 36:
        a, b, _ = draw(pairs, seed + 999 + i * 1000)
    else:
        a, b, _ = prev.base.draw(x, seed, 20000)
    z = x[a, b]
    keep = prev.base.prev.stops(z, T) == k
    if k == 36 and (len(a) != 3000 or not keep.all()):
        raise ValueError("Rare training draws do not match.")
    f = pairs.mean(1)
    y, z = f[a[keep, :36]], z[keep, :k]
    bank, route, _, _ = prev.predictions(y, z, len(f), T, k)
    active, X = design(y, z, route, k)
    old = bank["selective48"]
    mu = y.mean(1)
    # Learn a correction to the reservation mean. Leave unsupported rows unchanged.
    adjustment = control(f[a[:, :36]], f) if k == 24 else np.zeros(len(rule.COLUMNS) + 1)
    return np.column_stack([X, active, f.mean() - mu, old - mu[:, None]]), adjustment


def solve(groups, adjustments):
    # Ridge on active assignments with a zero signed mean error in each training
    # window. Iterate on the active set to account for interval clipping.
    data = np.vstack(groups)
    d = len(rule.COLUMNS)
    use = data[:, d].astype(bool)
    x = data[:, :d]
    target, prior, low, high = data[:, d + 1 :].T
    h = x[use].T @ x[use] / use.sum() + np.eye(d) * 0.001
    b = x[use].T @ target[use] / use.sum()
    ridge = np.linalg.solve(h, b)
    cuts = np.split(np.arange(len(x)), np.cumsum([len(g) for g in groups])[:-1])
    offset = adjustments[:, :-1]
    shift = adjustments[:, -1]
    w = ridge
    for _ in range(20):
        proposed = x @ w
        free = use & (proposed > low) & (proposed < high)
        fixed = np.where(use, np.clip(proposed, low, high), prior)
        rhs = target - np.where(free, 0, fixed)
        A = np.stack([(x[idx] * free[idx, None]).mean(0) for idx in cuts])
        c = np.array([rhs[idx].mean() for idx in cuts])
        A += offset
        c += shift
        m = np.linalg.solve(h, A.T)
        w = ridge + m @ np.linalg.solve(A @ m, c - A @ ridge)
        residual = np.where(use, np.clip(x @ w, low, high), prior) - target
        if np.max(abs(np.array([residual[idx].mean() for idx in cuts]) + offset @ w - shift)) < 1e-11:
            return w
    raise ArithmeticError("Calibration with clipping did not converge.")


def fit(auth, draw=prev.previous.rare):
    rows = []
    for k in (24, 36):
        training_sets = []
        correction = []
        for i, p in enumerate(auth):
            data, deltas = zip(*(training(p, i, seed, k, draw) for seed in DEV), strict=True)
            training_sets.append(np.vstack(data))
            correction.append(np.sum(deltas, axis=0) / len(training_sets[-1]))
        for scheme, idx in SCHEMES.items():
            selected = [training_sets[j] for j in idx]
            w = solve(selected, np.array([correction[j] for j in idx]))
            rows.append(
                dict(
                    scheme=scheme,
                    stop=k,
                    trials=sum(map(len, selected)),
                    **dict(zip(rule.COLUMNS, w, strict=True)),
                )
            )
    return rows


def windows(path):
    return [prev.previous.compress(a) for a in prev.base.prev.authentimem(path)[1:]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    prev.write("coefficients", fit(windows(args.auth)), folder=rule.OUT)
