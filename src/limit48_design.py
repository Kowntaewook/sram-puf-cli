"""Paired intervals. Hidden ranks and full readings enter only after estimation."""

import numpy as np

import limit48 as rule
import sides48_design as prior
import within48 as baseline
import within48_features as extra
from within48_design import packed

Survey = prior.Survey
MAIN = ("within48", "limit48")
CONTROLS = ("sides48", "lower_only", "upper_only", "floor_only", "reweight_only")


def predict(f, obs, full, picks, col, n, b, controls):
    offsets = f.offsets[full] if obs[1] is not None else None
    earlier, info = prior.predict(f, obs, offsets, n, b, False)
    ok, flag, use, guard, r, peak, q, se, floor = info
    old = earlier["sides48"]
    m, lo, hi = old
    bank = dict.fromkeys(MAIN + CONTROLS if controls else MAIN, old)
    h1 = h2 = h3 = lo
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
        left, right = baseline.coefficients(raw.T, a, c, guard, np.minimum, np.maximum, np.where)

        lower = np.where(use, np.maximum(0.0, m - se * np.maximum(0.25, left - r)), lo)
        upper = np.where(use, np.minimum(100.0, m + se * np.maximum(0.25, right + r)), hi)
        bank["within48"] = np.stack((m, lower, upper))
        low, high = rule.margins(raw.T, a, c, left, right, guard, se, floor, np.minimum, np.maximum, np.where)
        new_lo = np.where(use, np.maximum(0.0, m - low), lo)
        new_hi = np.where(use, np.minimum(100.0, m + high), hi)
        bank["limit48"] = np.stack((m, new_lo, new_hi))
        if controls:
            # Historical path: replace unprotected margins, then protected ones,
            # lower the inherited floor, and finally remove it.
            h2 = np.where(use, np.minimum(lower, np.maximum(0.0, m - 0.75 * floor)), lo)
            h1 = np.where(guard, lo, h2)
            h3 = np.where(use, np.minimum(lower, np.maximum(0.0, m - 0.57 * floor)), lo)
            bank["sides48"] = old
            bank["lower_only"] = np.stack((m, new_lo, upper))
            bank["upper_only"] = np.stack((m, lower, new_hi))
            bank["floor_only"] = np.stack((m, h2, upper))
            # Remove only the new floor to isolate unprotected lower recalibration.
            bare, _ = rule.margins(raw.T, a, c, left, right, guard, se, 0.0, np.minimum, np.maximum, np.where)
            bank["reweight_only"] = np.stack(
                (m, np.where(use & ~guard, np.maximum(0.0, m - bare), lower), upper)
            )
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

    old, new, earlier, lower, upper, floor_only, reweight = map(hits, (*MAIN, *CONTROLS))
    point, lo, hi = bank["within48"]
    _, left, right = bank["limit48"]
    previous = bank["sides48"]
    past = earlier & (lo > truth)
    sparse = k <= 1
    gained = ~old & new
    lost = old & ~new
    sampling = full - truth
    reading = point - full
    masks = {
        "eligible": ok,
        "model": use,
        "sparse": sparse,
        "applied": flag,
        "applied_true": flag & sparse,
        "protected": guard,
        "earlier_low": previous[1] > truth,
        "earlier_high": previous[2] < truth,
        "unprotected_low": h1 > truth,
        "guarded_low": h2 > truth,
        "partial_low": h3 > truth,
        "floor_recovered": past & floor_only,
        "partial_recovered": past & (h3 <= truth),
        "past_alert": past & flag,
        "past_saved_guard": (previous[1] > truth) & old & guard,
        "past_saved_alert": (previous[1] > truth) & old & flag,
        "past": past,
        "past_sparse": past & sparse,
        "past_guard": past & guard,
        "past_restored": past & new,
        "past_sampling_over": past & (sampling > 0),
        "past_reading_over": past & (reading > 0),
        "past_both": past & (sampling > 0) & (reading > 0),
        "past_reading_alone": past & (reading > point - lo),
        "past_positive_match": past & (matched > 0),
        "past_saved": (previous[1] > truth) & old,
        "old_low": lo > truth,
        "old_high": hi < truth,
        "total_low": left > truth,
        "total_high": right < truth,
        "sparse_old": sparse & old,
        "sparse_new": sparse & new,
        "sparse_earlier": sparse & earlier,
        "sparse_earlier_low": sparse & (previous[1] > truth),
        "sparse_earlier_high": sparse & (previous[2] < truth),
        "sparse_floor": sparse & floor_only,
        "sparse_reweight": sparse & reweight,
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
        "earlier_margin": point - previous[1],
        "old_margin": point - lo,
        "new_margin": point - left,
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
