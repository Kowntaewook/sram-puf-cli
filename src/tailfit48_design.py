"""Batch inference from the same paid rows as the CLI. Labels enter after prediction."""

from functools import lru_cache

import numpy as np

import recover48_design as prior
import tailfit48 as rule

Survey = prior.Survey
MAIN = ("recover48", "tailfit48")
CONTROLS = ("recall48", "lower_only", "upper_only", "flat_upper")


@lru_cache(maxsize=1)
def packed():
    base, trees = rule.model()
    array = np.zeros((len(trees), max(map(len, trees)), 4))
    for i, t in enumerate(trees):
        array[i, : len(t)] = t
    return base, array


def predict(f, observed, offsets, n, b, controls):
    history, info = prior.predict(f, observed, offsets, n, b, True)
    ok, _, flag, use, guard, _, pred = info
    old = history["recover48"]
    point, lo, hi = old
    bank = dict.fromkeys(MAIN + CONTROLS if controls else MAIN, old)
    if controls:
        bank["recall48"] = history["recall48"]
    peak = q = np.zeros_like(point)
    if b == 48 and use.any():
        stats = observed[0][0][0][0]
        _, B, W, P = stats
        se = np.sqrt(np.maximum(B, P) + W)
        x = prior.features(*observed[1], f.sizes, stats, offsets, n, b)
        score = 1 / (1 + np.exp(-prior.evaluate(x, *prior.packed(b, 1))))
        peak = x[:, rule.prior.FIELDS.index("peak")]
        q = prior.evaluate(np.column_stack((x, pred, score)), *packed())
        floor = np.where(info[5] & (pred <= 0), point - history["duet48"][1], 0.0)
        left, right = rule.margins(peak, q, pred, guard, se, floor, np.minimum, np.maximum, np.where)
        new_lo = np.where(use, np.maximum(0, point - left), lo)
        new_hi = np.where(use, np.minimum(100, point + right), hi)
        bank["tailfit48"] = np.stack((point, new_lo, new_hi))
        if controls:
            flat_hi = np.where(use & ~guard, np.minimum(100, point + se * np.maximum(0.25, 1.0 + pred)), hi)
            bank["flat_upper"] = np.stack((point, new_lo, flat_hi))
            bank["lower_only"] = np.stack((point, new_lo, hi))
            bank["upper_only"] = np.stack((point, lo, new_hi))
    return bank, (ok, flag, flag, use, guard, pred, peak, q, history["duet48"][1], history["duet48"][2])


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
    ok, before, flag, use, guard = (a.astype(bool) for a in info[:5])
    pred, peak, q, duet_lo, duet_hi, k, full = info[5:]

    def hits(name):
        _, lo, hi = bank[name]
        return (lo <= truth) & (truth <= hi) & (hi > lo)

    earlier, old, new, lower, upper, flat = map(
        hits, ("recall48", "recover48", "tailfit48", "lower_only", "upper_only", "flat_upper")
    )
    point, lo, hi = bank["recover48"]
    _, left, right = bank["tailfit48"]
    _, prev_lo, prev_hi = bank["recall48"]
    past = earlier & (hi < truth)
    old_cut = (duet_lo <= truth) & (truth <= duet_hi) & (prev_lo > truth)
    sparse = k <= 1
    lost = old & ~new
    sampling = truth - full
    reading = full - point
    masks = {
        "eligible": ok,
        "model": use,
        "sparse": sparse,
        "before": before,
        "before_true": before & sparse,
        "applied": flag,
        "applied_true": flag & sparse,
        "alert_changes": before != flag,
        "protected": guard,
        "protected_changed": guard & (hi != right),
        "past": past,
        "past_sparse": past & sparse,
        "past_guard": past & guard,
        "past_negative": past & (pred <= 0),
        "past_low_peak": past & (peak < 0.20),
        "past_both": past & (sampling > 0) & (reading > 0),
        "past_reading_under": past & (reading > 0),
        "past_sampling_under": past & (sampling > 0),
        "past_sampling_alone": past & (sampling > hi - point),
        "past_reading_alone": past & (reading > hi - point),
        "past_restored": past & new,
        "past_flat": past & flat,
        "old_cut": old_cut,
        "cut_old_hit": old_cut & old,
        "cut_new_hit": old_cut & new,
        "old_low": lo > truth,
        "old_high": hi < truth,
        "total_low": left > truth,
        "total_high": right < truth,
        "earlier_new_high": earlier & (right < truth),
        "sparse_old": sparse & old,
        "sparse_new": sparse & new,
        "sparse_earlier": sparse & earlier,
        "sparse_lower": sparse & lower,
        "sparse_upper": sparse & upper,
        "sparse_flat": sparse & flat,
        "sparse_old_low": sparse & (lo > truth),
        "sparse_old_high": sparse & (hi < truth),
        "sparse_new_low": sparse & (left > truth),
        "sparse_new_high": sparse & (right < truth),
        "flag_hit": sparse & flag & new,
        "quiet_hit": sparse & ~flag & new,
        "sparse_saved": sparse & ~old & new,
        "sparse_lost": lost & sparse,
        "gained": ~old & new,
        "lost": lost,
        "new_low": lost & (left > truth),
        "new_high": lost & (right < truth),
        "lower_wider": left < lo,
        "upper_wider": right > hi,
        "upper_tighter": right < hi,
    }
    sums = {
        "sampling": sampling,
        "reading": reading,
        "previous_margin": prev_hi - point,
        "old_margin": hi - point,
        "new_margin": right - point,
        "offset": pred,
        "quantile": q,
    }
    return dict(
        trials=len(k),
        **{name: int(mask.sum()) for name, mask in masks.items()},
        **{"past_" + name + "_sum": float(x[past].sum()) for name, x in sums.items()},
    )
