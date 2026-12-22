"""Paired intervals and evaluation-only decompositions on identical sampled boards."""

from functools import lru_cache

import numpy as np

import sides48_design as prior
import within48 as rule
import within48_features as extra

Survey = prior.Survey
MAIN = ("sides48", "within48")
CONTROLS = ("tailfit48", "lower_only", "upper_only", "uncalibrated")


@lru_cache(maxsize=2)
def packed(key):
    base, trees = rule.model()[key]
    nodes = np.zeros((len(trees), max(map(len, trees)), 4))
    for i, t in enumerate(trees):
        nodes[i, : len(t)] = t
    return base, nodes


def paths(x, q, r, se, m, protected, earlier, old, use):
    # Sequential historical changes isolate the linear update, joint cap,
    # upper cap and protected endpoint, in that order.
    named = dict(zip(prior.model.rule.FIELDS, x.T, strict=True))
    basis = prior.rule.basis(named, r, q, np.minimum, np.maximum)

    def linear(weights):
        return sum(k * v for k, v in zip(weights, basis, strict=True))

    a = np.clip(linear(prior.rule.LOW), -0.12, 0.25)
    b = np.clip(linear(prior.rule.HIGH), -0.35, 0.28)
    trim = np.maximum(0, a + b - 0.10) / 2
    base = np.minimum(3.4, 1.32 * q + np.clip(q - 0.8, 0, 0.6))

    def misses(coef):
        return np.where(use & ~protected, np.minimum(100.0, m + se * np.maximum(0.25, coef + r)), earlier)

    h1 = misses(base + b)
    h2 = misses(base + b - trim)
    h3 = misses(np.minimum(2.70, base + b - trim))
    if not np.array_equal(h3[~protected], old[~protected]):
        raise ArithmeticError("Historical upper decomposition changed")
    return h1, h2, h3


def predict(f, obs, full, picks, col, n, b, controls):
    offsets = f.offsets[full] if obs[1] is not None else None
    earlier, info = prior.predict(f, obs, offsets, n, b, False)
    ok, flag, use, guard, r, peak, q, se, floor = info
    old = earlier["sides48"]
    m, lo, hi = old
    bank = dict.fromkeys(MAIN + CONTROLS if controls else MAIN, old)
    h1 = h2 = h3 = hi
    matched = np.zeros_like(m)
    if b == 48 and use.any():
        x = prior.model.features(*obs[1], f.sizes, obs[0][0][0][0], offsets, n, b)
        p = 1 / (1 + np.exp(-prior.model.evaluate(x, *prior.model.packed(48, 1))))
        if not np.array_equal(guard, use & (p >= rule.recover48.BUFFER)):
            raise ArithmeticError("Protection changed")
        z = extra.build(f, obs, full, picks, col, se, n)
        matched = z[:, 0]
        raw = np.column_stack((x, r, p, q, z))
        features = raw.astype("f4").astype(float)
        a, c = (prior.model.evaluate(features, *packed(k)) for k in ("lower", "upper"))
        left, right = rule.coefficients(raw.T, a, c, guard, np.minimum, np.maximum, np.where)

        def endpoints(low, high):
            return np.stack(
                (
                    m,
                    np.where(use, np.maximum(0.0, m - se * np.maximum(0.25, low - r)), lo),
                    np.where(use, np.minimum(100.0, m + se * np.maximum(0.25, high + r)), hi),
                )
            )

        new = endpoints(left, right)
        bank["within48"] = new
        if controls:
            bank["tailfit48"] = earlier["tailfit48"]
            bank["lower_only"] = np.stack((m, new[1], hi))
            bank["upper_only"] = np.stack((m, lo, new[2]))
            bank["uncalibrated"] = endpoints(a, c)
            h1, h2, h3 = paths(x, q, r, se, m, guard, bank["tailfit48"][2], hi, use)
    return bank, (ok, flag, use, guard, r, peak, q, se, floor, matched, h1, h2, h3)


def draw(f, ids, n, b, rng, controls):
    obs, (picks, col) = f.draw(ids, n, b, rng, check=True)
    full = np.column_stack((f.pilots[ids], picks[:, : n - 3]))
    bank, info = predict(f, obs, full, picks, col, n, b, controls)
    if not controls:
        return bank, None
    # Join population ranks and hypothetical full measurements after prediction.
    top = np.zeros(f.N, dtype=np.int8)
    top[np.argsort(-f.y, kind="stable")[: int(np.ceil(0.05 * f.N))]] = 1
    k = top[f.pilots[ids]].sum(1) + top[picks].sum(1)
    rem, q = (v[ids] for v in f.layout(b))
    w = (rem / np.maximum(1, q))[np.arange(len(ids))[:, None], f.labels[picks]]
    whole = (f.pilot_y[ids].sum(1) + (w * f.y[picks]).sum(1)) / f.N
    return bank, np.stack((*info, k, whole))


def observed_counts(bank, info, truth):
    ok, flag, use, guard = (v.astype(bool) for v in info[:4])
    _r, _peak, _q, _se, _floor, matched, h1, h2, h3, k, full = info[4:]

    def hits(name):
        _, lo, hi = bank[name]
        return (lo <= truth) & (truth <= hi) & (hi > lo)

    old, new, earlier, lower, upper, plain = map(hits, (*MAIN, *CONTROLS))
    point, lo, hi = bank["sides48"]
    _, left, right = bank["within48"]
    previous = bank["tailfit48"]
    past = earlier & (hi < truth)
    sparse = k <= 1
    gained = ~old & new
    lost = old & ~new
    sampling = truth - full
    reading = full - point
    masks = {
        "eligible": ok,
        "model": use,
        "sparse": sparse,
        "applied": flag,
        "applied_true": flag & sparse,
        "protected": guard,
        "earlier_low": previous[1] > truth,
        "earlier_high": previous[2] < truth,
        "linear_high": h1 < truth,
        "trim_high": h2 < truth,
        "cap_high": h3 < truth,
        "past": past,
        "past_sparse": past & sparse,
        "past_guard": past & guard,
        "past_restored": past & new,
        "past_sampling_under": past & (sampling > 0),
        "past_reading_under": past & (reading > 0),
        "past_both": past & (sampling > 0) & (reading > 0),
        "past_reading_alone": past & (reading > hi - point),
        "past_negative_match": past & (matched < 0),
        "past_saved": (previous[2] < truth) & old,
        "old_low": lo > truth,
        "old_high": hi < truth,
        "total_low": left > truth,
        "total_high": right < truth,
        "sparse_old": sparse & old,
        "sparse_new": sparse & new,
        "sparse_earlier": sparse & earlier,
        "sparse_earlier_low": sparse & (previous[1] > truth),
        "sparse_earlier_high": sparse & (previous[2] < truth),
        "sparse_raw": sparse & plain,
        "sparse_lower": sparse & lower,
        "sparse_upper": sparse & upper,
        "sparse_old_low": sparse & (lo > truth),
        "sparse_old_high": sparse & (hi < truth),
        "sparse_new_low": sparse & (left > truth),
        "sparse_new_high": sparse & (right < truth),
        "sparse_saved": sparse & gained,
        "sparse_lost": sparse & lost,
        "gained": gained,
        "lost": lost,
        "new_low": lost & (left > truth),
        "new_high": lost & (right < truth),
        "saved_low": gained & (lo > truth),
        "saved_high": gained & (hi < truth),
    }
    terms = {
        "sampling": sampling,
        "reading": reading,
        "earlier_margin": previous[2] - point,
        "old_margin": hi - point,
        "new_margin": right - point,
    }
    counts = dict(
        trials=len(k),
        **{key: int(v.sum()) for key, v in masks.items()},
        **{"past_" + key + "_sum": float(v[past].sum()) for key, v in terms.items()},
    )
    for band, group in (("unprotected", ~guard), ("quiet", guard & ~flag), ("alert", guard & flag)):
        take = sparse & group
        counts[band + "_sparse"] = int(take.sum())
        for label, low, high in (("old", lo, hi), ("new", left, right)):
            counts[band + "_" + label + "_low"] = int((take & (low > truth)).sum())
            counts[band + "_" + label + "_high"] = int((take & (high < truth)).sum())
            counts[band + "_" + label + "_width_sum"] = float((high[take] - low[take]).sum())
    return counts
