"""Predict both endpoints from paid rows, then join labels for paired diagnostics."""

import numpy as np

import recover48_design as model
import sides48 as rule
import tailfit48_design as prior

Survey = prior.Survey
MAIN = ("tailfit48", "sides48")
CONTROLS = ("recover48", "lower_only", "upper_only", "no_buffer", "keep_buffer")


def predict(f, observed, offsets, n, b, controls):
    history, info = model.predict(f, observed, offsets, n, b, True)
    ok, _, flag, use, guard, cut, r = info
    base = history["recover48"]
    point, lo, hi = base
    bank = dict.fromkeys(MAIN + CONTROLS if controls else MAIN, base)
    zeros = np.zeros_like(point)
    peak = q = se = floor = zeros
    if b == 48 and use.any():
        stats = observed[0][0][0][0]
        _, B, W, P = stats
        se = np.sqrt(np.maximum(B, P) + W)
        x = model.features(*observed[1], f.sizes, stats, offsets, n, b)
        score = 1 / (1 + np.exp(-model.evaluate(x, *model.packed(b, 1))))
        if np.any(use & ((score >= model.rule.ALARM) != flag)):
            raise ArithmeticError("Alarm changed")
        q = model.evaluate(np.column_stack((x, r, score)), *prior.packed())
        values = dict(zip(model.rule.FIELDS, x.T, strict=True))
        peak = values["peak"]
        floor = np.where(cut & (r <= 0), point - history["duet48"][1], 0.0)
        ops = (np.minimum, np.maximum, np.where)
        a, c = prior.rule.margins(peak, q, r, guard, se, floor, *ops)
        left, right = rule.margins(values, r, q, guard, se, floor, *ops)
        old_lo = np.where(use, np.maximum(0.0, point - a), lo)
        old_hi = np.where(use, np.minimum(100.0, point + c), hi)
        new_lo = np.where(use, np.maximum(0.0, point - left), lo)
        new_hi = np.where(use, np.minimum(100.0, point + right), hi)
        bank["tailfit48"] = np.stack((point, old_lo, old_hi))
        bank["sides48"] = np.stack((point, new_lo, new_hi))
        if controls:
            _, plain = prior.rule.margins(peak, q, r, False, se, floor, *ops)
            bank["no_buffer"] = np.stack(
                (point, old_lo, np.where(guard, np.minimum(100.0, point + plain), old_hi))
            )
            bank["lower_only"] = np.stack((point, new_lo, old_hi))
            bank["upper_only"] = np.stack((point, old_lo, new_hi))
            bank["keep_buffer"] = np.stack((point, new_lo, np.where(guard, old_hi, new_hi)))
    return bank, (ok, flag, use, guard, r, peak, q, se, floor)


def draw(f, ids, n, b, rng, controls):
    obs, (picks, _) = f.draw(ids, n, b, rng, check=True)
    full = np.column_stack((f.pilots[ids], picks[:, : n - 3]))
    offsets = f.offsets[full] if obs[1] is not None else None
    bank, info = predict(f, obs, offsets, n, b, controls)
    if not controls:
        return bank, None
    # Evaluation only. At fixed board IDs, replace short readings with full
    # scores without changing the sampling weights to separate the two errors.
    top = np.zeros(f.N, dtype=np.int8)
    top[np.argsort(-f.y, kind="stable")[: int(np.ceil(0.05 * f.N))]] = 1
    k = top[f.pilots[ids]].sum(1) + top[picks].sum(1)
    rem, q = (v[ids] for v in f.layout(b))
    weight = (rem / np.maximum(1, q))[np.arange(len(ids))[:, None], f.labels[picks]]
    full_est = (f.pilot_y[ids].sum(1) + (weight * f.y[picks]).sum(1)) / f.N
    return bank, np.stack((*info, k, full_est))


def observed_counts(bank, info, truth):
    ok, flag, use, guard = (a.astype(bool) for a in info[:4])
    r, peak, _q, _se, floor, k, full = info[4:]

    def hits(name):
        _, lo, hi = bank[name]
        return (lo <= truth) & (truth <= hi) & (hi > lo)

    old, new, earlier, lower, upper, plain, keep = map(hits, (*MAIN, *CONTROLS))
    point, lo, hi = bank["tailfit48"]
    _, left, right = bank["sides48"]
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
        "past": past,
        "past_sparse": past & sparse,
        "past_restored": past & new,
        "past_guard": past & guard,
        "past_weak": past & (peak < 0.2),
        "past_floor": past & (floor > 0),
        "past_nonnegative": past & (r >= 0),
        "past_both": past & (sampling > 0) & (reading > 0),
        "past_sampling_over": past & (sampling > 0),
        "past_reading_over": past & (reading > 0),
        "past_sampling_alone": past & (sampling > point - lo),
        "past_reading_alone": past & (reading > point - lo),
        "old_low": lo > truth,
        "old_high": hi < truth,
        "total_low": left > truth,
        "total_high": right < truth,
        "sparse_old": sparse & old,
        "sparse_new": sparse & new,
        "sparse_earlier": sparse & earlier,
        "sparse_lower": sparse & lower,
        "sparse_upper": sparse & upper,
        "sparse_plain": sparse & plain,
        "sparse_keep": sparse & keep,
        "sparse_old_low": sparse & (lo > truth),
        "sparse_old_high": sparse & (hi < truth),
        "sparse_new_low": sparse & (left > truth),
        "sparse_new_high": sparse & (right < truth),
        "sparse_saved": sparse & gained,
        "sparse_lost": sparse & lost,
        "old_buffer_hits": old & ~plain,
        "sparse_buffer_hits": sparse & old & ~plain,
        "gained": gained,
        "lost": lost,
        "new_low": lost & (left > truth),
        "new_high": lost & (right < truth),
        "saved_low": gained & (lo > truth),
        "saved_high": gained & (hi < truth),
    }
    sums = {
        "sampling": sampling,
        "reading": reading,
        "earlier_margin": point - bank["recover48"][1],
        "old_margin": point - lo,
        "new_margin": point - left,
    }
    counts = dict(
        trials=len(k),
        **{name: int(mask.sum()) for name, mask in masks.items()},
        **{"past_" + name + "_sum": float(x[past].sum()) for name, x in sums.items()},
    )
    for name, subset in (("unprotected", ~guard), ("quiet", guard & ~flag), ("alert", guard & flag)):
        m = subset & sparse
        counts[name + "_sparse"] = int(m.sum())
        for prefix, low, high in (("old", lo, hi), ("new", left, right)):
            counts[name + "_" + prefix + "_low"] = int((m & (low > truth)).sum())
            counts[name + "_" + prefix + "_high"] = int((m & (high < truth)).sum())
            counts[name + "_" + prefix + "_width_sum"] = float((high[m] - low[m]).sum())
    return counts
