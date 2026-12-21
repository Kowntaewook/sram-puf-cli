"""Batched calibration and one-at-a-time checks on the original paid schedule."""

from statistics import fmean

import numpy as np

import band48 as rule
import order48_study as old
from order48_study import base, prev

METHODS = ("order48", "band48", "selective48", "joint")
VARIANTS = ("mean_only", "equal_residual")


def profile(pairs):
    # Encode board-level votes independently of all other boards.
    result = {}
    for sign in (-1, 1):
        votes = np.zeros((len(pairs), 9), dtype=np.int8)
        for i, p in enumerate(pairs):
            j = rule.vote(p, sign)
            if j is not None:
                votes[i, j] = 1
        result[sign] = votes
    return result


def project(scores, edge, sign, ratio):
    x = sign[:, None] * (scores - edge[:, None])
    inside = (x > rule.LOW) & (x < rule.HIGH)
    size = inside.sum(1)
    point = edge + sign * ratio * (x * inside).sum(1) / np.maximum(size, 1)
    return point, size


def proposals(pairs, ids, triples, stops, scheme):
    # Use the same accurately summed means as the CLI at the two open boundaries.
    y = np.array([fmean(p) for p in pairs])[ids]
    m = np.median(pairs, axis=1)[ids]
    sorted_y = np.sort(y, axis=1)
    sign = np.where(sorted_y[:, 1] - sorted_y[:, 0] < sorted_y[:, -1] - sorted_y[:, -2], 1, -1)
    edge = np.where(sign == 1, pairs.min(1)[ids].min(1), pairs.max(1)[ids].max(1))
    profiles = profile(pairs)
    votes = np.zeros(len(y), int)
    for direction in profiles:
        ix = np.flatnonzero(sign == direction)
        votes[ix] = profiles[direction][ids[ix]].sum(1).max(1)
    robust = votes >= rule.VOTES
    r, t = rule.ratios(scheme)
    mean, n = project(y, edge, sign, r)
    mid, b = project(m, edge, sign, t)
    delta = y - m
    equal = delta.mean(1)
    residual = equal.copy()
    for j in np.flatnonzero(stops == 36):
        slots = prev.rule.influential(triples[j].tolist())
        if slots:
            rest = np.delete(delta[j], slots)
            residual[j] = delta[j, slots].sum() / len(pairs) + (1 - len(slots) / len(pairs)) * rest.mean()
    support = np.where(robust, b, n)
    return {
        "band48": (np.where(robust, mid + residual, mean), support),
        "mean_only": (mean, n),
        "equal_residual": (np.where(robust, mid + equal, mean), support),
    }, robust


def check_one(pairs, a, b, z, t, k, scheme, expected, band, robust):
    n = base.PREFIX[t]
    data = {
        "prefix": [
            {"pairs_pct": pairs[j].tolist(), "triple": [v + 1 for v in base.boot.TRIPLES[c]], "mismatches": 0}
            for j, c in zip(a[:n], b[:n], strict=True)
        ],
        "continuation_pct": z[n:k].tolist(),
    }
    out = rule.calculate(data, len(pairs), t, k, scheme=scheme)
    np.testing.assert_allclose(
        [out[v] for v in ("verification_pct", "lower_pct", "upper_pct")], expected, rtol=0, atol=1e-10
    )
    if out["band_used"] != band or (out["choice"] == "band_median") != robust:
        raise ValueError("Calculator path mismatch.")
    if (out["union_boards"], out["records"]) != (max(n, k), 9 * n + 3 * max(0, k - n)) or max(n, k) > 48:
        raise ValueError("Invoice mismatch.")


def evaluate(pairs, a, b, t, scheme, conditional=False):
    d = old.measure(pairs, a, b, t, scheme)
    if conditional and not np.all(d["ns"] == 36):
        raise ValueError("Invalid rare sample.")
    baseline = d["obs"]["order48"]
    d["obs"] = {m: d["obs"][m] for m in METHODS if m != "band48"}
    d["band"] = np.zeros(len(a), bool)
    d["median"] = np.zeros(len(a), bool)
    d["boundary"] = np.zeros(len(a), bool)
    z = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)[a, b]
    ix = np.flatnonzero(d["used"])
    for m in ("band48", *VARIANTS):
        d["obs"][m] = baseline.copy()
    if len(ix):
        if t != 0.2 or not np.isin(d["ns"][ix], [24, 36]).all():
            raise ValueError("Unexpected route.")
        # Only the first 24 assigned triples can affect influential slot selection.
        versions, robust = proposals(pairs, a[ix, :36], z[ix, :24], d["ns"][ix], scheme)
        for name, (raw, size) in versions.items():
            ok = size >= rule.SUPPORT
            pos = ix[ok]
            point = np.clip(raw[ok], baseline[pos, 1], baseline[pos, 2])
            d["obs"][name][pos, 0] = point
            if name == "band48":
                d["band"][pos] = True
                d["median"][pos] = robust[ok]
                d["boundary"][pos] = point != raw[ok]
    for obs in d["obs"].values():
        if not np.isfinite(obs).all() or not np.array_equal(obs[:, 1:], baseline[:, 1:]):
            raise ValueError("Non-finite estimate or changed endpoints.")
    paths = np.column_stack([d[k] for k in ("ns", "used", "counts", "band", "median", "boundary")])
    for j in np.unique(paths, axis=0, return_index=True)[1]:
        check_one(
            pairs,
            a[j],
            b[j],
            z[j],
            t,
            int(d["ns"][j]),
            scheme,
            d["obs"]["band48"][j],
            d["band"][j],
            d["median"][j],
        )
    return d
