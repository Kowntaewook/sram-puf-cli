"""Replay stress cases after the block-scale and single-unseen-board changes."""

import argparse
from pathlib import Path

import numpy as np

import drift48 as rule
import drift48_study as study
from drift48_batch import select
from drift48_study import base, score, write


def compress(pairs):
    return pairs.mean() + (pairs - pairs.mean()) * 0.50 / pairs.mean(1).std()


def rare(pairs, seed):
    x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
    out = []
    left = 3000
    for b in range(500):
        ids, cols, z = base.draw(x, seed + b, 20000)
        take = np.flatnonzero(base.prev.stops(z, 0.2) == 36)[:left]
        out.append((ids[take], cols[take]))
        left -= len(take)
        if not left:
            break
    a, c = (np.vstack(parts) for parts in zip(*out, strict=True))
    return a, c, b * 20000 + (int(take[-1]) + 1 if not left else 20000)


def cases(m3, auth):
    yield from study.scenarios(m3, auth[0])
    yield "auth_0.50_later", compress(auth[1])
    spike = np.full_like(m3, 3.7)
    spike[0] += 8
    yield "plus8_one", spike
    noisy = m3.mean(1)[:, None] + np.array([7.2 * (0 in pair) - 1.6 for pair in base.boot.PAIRS])
    np.testing.assert_allclose(noisy.mean(1), m3.mean(1), atol=1e-12, rtol=0)
    yield "position_noise", noisy


def evaluate(name, pairs, ids, cols, proposals=None):
    f = pairs.mean(1)
    x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
    z = x[ids, cols]
    conditional = proposals is not None
    if conditional and not np.all(base.prev.stops(z, 0.2) == 36):
        raise ValueError("Wrong conditional stop.")
    for t in (0.2,) if conditional else base.TARGETS:
        ns = base.prev.stops(z, t)
        parts = []
        for k in base.SIZES:
            mask = ns == k
            if not mask.any():
                continue
            y = f[ids[mask, : base.PREFIX[t]]]
            bank, old_flags = study.predict(y, z[mask, :k], len(f), t, k)
            p, l, r = bank["balanced"].T
            new, flags, _ = select(y, len(f), (p, (l + r) / 2, (r - l) / 2))
            if np.any(old_flags & ~flags):
                raise ArithmeticError("Unexpected reversal of initial mean routing.")
            for flag in (True, False):
                idx = np.flatnonzero(flags == flag)
                if len(idx):
                    j = np.flatnonzero(mask)[idx[0]]
                    study.check_live(pairs, ids[j], cols[j], z[j], t, k, new[idx[0]], initial=False)
            parts.append(
                (
                    k,
                    {"balanced": bank["balanced"], "initial": bank["auto"], "auto": new},
                    {"initial": int(old_flags.sum()), "auto": int(flags.sum())},
                )
            )
        if not conditional:
            parts.append(
                (
                    "all",
                    {m: np.vstack([d[m] for _, d, _ in parts]) for m in parts[0][1]},
                    {m: sum(v[m] for _, _, v in parts) for m in ("initial", "auto")},
                )
            )
        for k, bank, counts in parts:
            for m, values in bank.items():
                yield dict(
                    scenario=name,
                    target=t,
                    stop=k,
                    kind="conditional" if conditional else "ordinary",
                    method=m,
                    proposals=proposals,
                    switches=counts.get(m),
                    supported=int(len(values) >= 3000),
                    **score(values, f.mean(), 8 if k == "all" else 24),
                )


def run(m3, auth, draw=rare):
    for row in rule.read("routing"):
        n = base.PREFIX[float(row["target"])]
        if rule.choose(float(row["min_se_pp"]), float(row["min_core_pp"]), n):
            raise ArithmeticError("Cannot reuse historical external scores.")
    rows = []
    for name, pairs in cases(m3, auth):
        ids, cols, _ = base.draw(pairs[:, base.boot.TRIPLE_PAIRS].mean(2), 25007001, 20000)
        rows.extend(evaluate(name, pairs, ids, cols))
        if name in ("auth_0.50", "auth_0.50_later"):
            a, c, q = draw(pairs, 25008000 if name == "auth_0.50" else 25009000)
            if len(a):
                rows.extend(evaluate(name, pairs, a, c, q))
    write("follow", rows, folder=rule.OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m3", type=Path, required=True)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    base.verify_model()
    run(study.rates(args.m3)[0], base.prev.authentimem(args.auth)[1:])
