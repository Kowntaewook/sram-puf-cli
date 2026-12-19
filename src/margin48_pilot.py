"""Pilot moments and calibration from existing chip compositions."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from margin48_batch import inputs
from margin48_external import parameters
from margin48_groups import RISK, labels
from margin48_inverse import invert
from strata48_method import PREFIX
from strata48_replay import LABELS, RARE, conditional, prev
from taper48_external import CELLS, COHORTS
from taper48_mixture import matched


def batches(i, f, x, stage, fast):
    seed = 20500101 + 1000 * stage + 10 * i
    count = 24000 if stage == 0 else 37000
    ids, cols = prev.draw(len(f), seed, count)
    for t, n in PREFIX.items():
        ns = prev.stops(x[ids, cols], t)
        for k in (24, 36, 48):
            if (t, k) in RARE:
                b, c, _ = conditional(
                    x,
                    t,
                    k,
                    seed + 1 + RARE.index((t, k)),
                    1700 if stage == 0 else 3200,
                    inverse=invert if fast else None,
                )
            else:
                b, c = ids[ns == k], cols[ns == k]
            yield t, k, f[b[:, :n]], x[b[:, :k], c[:, :k]], f.mean(), (ns == k).mean()


def framesets(first, later, names):
    frames = [prev.prepare(p)[:2] for p in (first, later)]
    for name in names:
        for frame, _ in matched(frames, np.zeros(len(first), int), name):
            yield frame


def masks():
    ids = [(name, p, t, k) for name in COHORTS["known"] for p in LABELS for t, k in CELLS]
    return {g: np.array([key in group for key in ids]) for g, group in labels().items()}


def fit(q, p, reg, mult, protect, loss, flag, alternate):
    tags = masks()
    d = len(q[0]) - 5
    gram = q[:, :d, :d]
    mean = q[:, 0, :d]
    cross = q[:, :d, -1]
    start = q[:, 0, -1]
    initial = q[:, -1, -1]
    partial, tilt, _stable, joint, base = [
        np.column_stack((abs(q[:, 0, i]), np.sqrt(q[:, i, i]))) for i in range(-5, 0)
    ]
    cell = np.arange(len(q)) % 12
    frame = np.arange(len(q)) // 24
    risky = np.array([CELLS[i] in RISK for i in cell])
    weight = 0.7 + 1.3 * p
    norm = (weight[:, None, None] * gram + mean[:, :, None] * mean[:, None, :]).reshape(-1, 12, d, d).sum(0)
    trans = np.linalg.inv(np.linalg.cholesky(norm + reg * np.eye(d)))
    pools = [
        *(frame == i for i in range(8)),
        *(cell % 3 == i for i in range(3)),
        *(tags[n] for n in ("loss47", "loss8", "loss13", "loss11", "loss19", "loss25", "prior143")),
    ]
    groups = np.array([a / a.sum() for a in pools])
    margins = np.array(
        [[0.0015, 0.0005]] * 8
        + [[0.001, 0.0008]] * 3
        + [
            [0.002, 0.003],
            [0.005, 0.005],
            [0.002, 0.002],
            [0.002, 0.003],
            [0.002, 0.002],
            [0.0006, 0.001],
            [0.0005, 0.0006],
        ]
    )
    if alternate:
        margins = np.array(
            [[0.0004, 0.0006]] * 8
            + [[0.0005, 0.001]] * 3
            + [
                [0.002, 0.003],
                [0.004, 0.005],
                [0.001, 0.001],
                [0.002, 0.003],
                [0.002, 0.002],
                [0.0006, 0.001],
                [0.0005, 0.0006],
            ]
        )
        importance = (
            protect * 15000 * np.array([1, 4, 2, 1, 2, 1, 4, 1, 2, 2, 2, 2, 1, 2, 1, 1, 3, 1])[:, None]
        )
    else:
        importance = (
            protect * 40000 * np.array([1, 1, 1, 1, 1, 1, 1, 1, 3, 3, 3, 3, 1, 2, 1, 1, 2, 1])[:, None]
        )
    limits = groups @ base - margins
    nat_bias = abs((p * start).reshape(-1, 3).sum(1))
    nat_rmse = np.sqrt((p * initial).reshape(-1, 3).sum(1))

    def fn(z):
        beta = np.einsum("ijk,ij->ik", trans, z.reshape(12, d))
        u = beta[cell]
        step = (gram @ u[:, :, None])[:, :, 0]
        B = start + (mean * u).sum(1)
        M = initial + ((step + 2 * cross) * u).sum(1)
        A = np.sqrt(B * B + 1e-7)
        R = np.sqrt(np.maximum(M, 1e-12))
        current = np.column_stack((A, R))
        cost = weight @ M + B @ B + reg * (beta**2).sum()
        gb = 2 * B
        gm = weight.copy()
        ordinary = (p * B).reshape(-1, 3).sum(1)
        natural = np.sqrt((p * M).reshape(-1, 3).sum(1))
        for val, limit, der, scale in (
            (abs(ordinary), nat_bias, gb, np.sign(ordinary)),
            (natural, nat_rmse, gm, 0.5 / natural),
        ):
            gap = np.maximum((val - limit).reshape(-1, 8).mean(1) + 0.00035, 0)
            cost += 2500 * (gap @ gap)
            der += 625 * p * np.repeat(np.repeat(gap, 8) * scale, 3)
        gap = np.maximum(groups @ current - limits, 0)
        cost += (importance * gap**2).sum()
        grad = 2 * groups.T @ (importance * gap)
        for ref, mask, margin, factor in (
            (base, True, 0, 70),
            (base, tags["loss47"], 0.002, 200),
            (base, tags["loss8"], 0.003, 320 * loss),
            (partial, tags["loss8"], 0.002, 3 * loss),
            (joint, tags["loss47"], 0.001, 240),
            (tilt, tags["loss19"], 0.005, 800),
            (base, tags["loss13"] | tags["loss11"], 0.0003, 140),
        ):
            over = np.maximum(current - ref + margin, 0) * np.array(mask).reshape(-1, 1)
            cost += factor * (over**2).sum()
            grad += 2 * factor * over
        for ref, factor in ((base, 1800), (joint, 850), (partial, 520 if alternate else 1500)):
            delta = current - ref
            both = np.maximum(delta.min(1) + 0.002, 0)
            cap = np.minimum(both, 0.005)
            cost += factor * cap @ (2 * both - cap)
            grad[np.arange(len(q)), delta.argmin(1)] += 2 * factor * cap
        risk = (
            np.maximum(M - B**2 - (q[:, -2, -2] - q[:, 0, -2] ** 2) + (0.0002 if alternate else -0.0005), 0)
            * risky
        )
        cost += mult * 12000 * risk @ risk
        gm += mult * 24000 * risk
        gb -= mult * 48000 * risk * B
        # Encourage a conservative reduction of the last step in high variance cells.
        anchor = beta.copy()
        anchor[[i for i, c in enumerate(CELLS) if c in RISK], 1] += 0.65
        penalty = flag * reg
        cost += penalty * (anchor**2).sum()
        gb += grad[:, 0] * B / A
        gm += grad[:, 1] * 0.5 / R
        raw = (
            (2 * gm[:, None] * (step + cross) + gb[:, None] * mean).reshape(-1, 12, d).sum(0)
            + 2 * reg * beta
            + 2 * penalty * anchor
        )
        return cost, np.einsum("ijk,ik->ij", trans, raw).ravel()

    result = minimize(
        fn, np.zeros(12 * d), jac=True, method="L-BFGS-B", options={"maxiter": 550, "ftol": 1e-11}
    )
    return np.einsum("ijk,ij->ik", trans, result.x.reshape(12, d)).round(7)


def adjust(beta, alternative):
    # At the two final stops that exhibited variance inflation, favor the
    # fit with weaker constraints on mean bias. At earlier stops keep the first fit.
    for j, (t, k) in enumerate(CELLS):
        if (t, k) in RISK and k == 48:
            beta[j] = 0.35 * beta[j] + 0.65 * alternative[j]
    beta = 0.80 * beta
    # Directional early-stop sensitivities chosen during pilot comparisons.
    for cell, amount in (((0.5, 24), 0.002), ((0.5, 36), 0.0015), ((0.3, 24), -0.002), ((0.2, 36), -0.004)):
        beta[CELLS.index(cell), 0] += amount
    return beta.round(8)


def intervals(errors, level=0.975):
    # Compare fixed midpoint offsets. Minimize the worst frame quantile for each cell.
    offsets = np.arange(-12, 13) * 0.005
    quant = np.array([[np.quantile(np.abs(e + s), level, method="higher") for s in offsets] for e in errors])
    width = quant.max(0)
    index = np.argmin(width + 0.05 * abs(offsets))
    return offsets[index], np.ceil(width[index] * 200) / 200, np.ceil(width[12] * 200) / 200


def sample(job):
    i, f, x, stage, beta, fast = job
    output = []
    for j, (t, k, y, z, m, p) in enumerate(batches(i, f, x, stage, fast)):
        assert (t, k) == CELLS[j]
        design, bank = inputs(y, z, len(f), t, k)
        mat = np.column_stack(
            (design, *[bank[v][0] - m for v in ("partial", "tilt_free", "stable", "joint", "taper")])
        )
        if stage:
            output.append(mat[:, -1] + mat[:, :-5] @ beta[j])
        else:
            output.append((mat.T @ mat / len(y), p))
    return output


def verify(path, workers, fast):
    prev.verify()
    _, first, later = prev.authentimem(path)
    frames = list(framesets(first, later, COHORTS["known"]))
    with ProcessPoolExecutor(max_workers=workers) as pool:

        def collect(stage, beta):
            jobs = [(i, f, x, stage, beta, fast) for i, (f, x) in enumerate(frames)]
            return [item for frame in pool.map(sample, jobs) for item in frame]

        q, p = map(np.asarray, zip(*collect(0, None), strict=True))
        beta = adjust(fit(q, p, 0.004, 0.3, 1, 1, 0.1, False), fit(q, p, 0.002, 1, 0.2, 2, 4, True))
        errors = collect(1, beta)
    for j, cell in enumerate(CELLS):
        *width, w = parameters()[cell]
        np.testing.assert_allclose(beta[j], w, atol=1e-8, rtol=0)
        np.testing.assert_allclose(intervals(errors[j::12]), width, atol=1e-12, rtol=0)
    print("Matched all twelve frozen rows.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--workers", default=3, type=int)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    verify(args.data, args.workers, not args.portable)
