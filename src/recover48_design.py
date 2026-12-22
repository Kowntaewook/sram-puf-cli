"""Prediction from paid observations and paired audits that add labels afterwards."""

from functools import lru_cache

import numpy as np
from numba import njit

import recall48_design as prior
import recover48 as rule

MAIN = ("recall48", "recover48")
CONTROLS = ("duet48", "no_buffer", "alarm_buffer", "no_floor")


class Survey(prior.Survey):
    def calculate(self, pilots, labels, w, left, q, scores, noise, n, b):
        obs = super().calculate(pilots, labels, w, left, q, scores, noise, n, b)
        if obs[0][0][2] is None:
            return obs, None
        return obs, (
            np.column_stack([self.y[pilots], scores]),
            np.column_stack([self.labels[pilots], labels]),
        )


def features(scores, groups, sizes, stats, offsets, n, b):
    """Inputs comprise the paid row scores and offsets on the full prefix only."""
    _, between, _, pool = stats
    sd = scores.std(1, ddof=1)
    sd = np.where(sd > 0, sd, 1.0)
    z = (scores - scores.mean(1)[:, None]) / sd[:, None]
    ratios = np.divide(between, pool, out=np.zeros_like(pool), where=pool > 0)
    variances = []
    for j in range(len(sizes)):
        mask = groups == j
        count = mask.sum(1)
        mean = (z * mask).sum(1) / count
        variances.append((((z - mean[:, None]) ** 2) * mask).sum(1) / np.maximum(count - 1, 1))
    j = np.argmax(variances, axis=0)
    mask = groups == j[:, None]
    count = mask.sum(1)
    g = np.partition(np.where(mask, z, -50.0), (-1, -2, -3, -4), axis=1)
    outside = np.where(mask, -50.0, z).max(1)
    center = (z * mask).sum(1) / count
    ref = (scores * ~mask).sum(1) / (b - count)
    valid_ref = ref > 0
    ref = np.where(valid_ref, ref, 1.0)
    gs = np.where(mask, scores / ref[:, None], 0.0)
    peak = offsets.mean(1).max(1) / sd
    ag = (((offsets * mask[:, :n, None]).sum(1) / np.maximum(1, mask[:, :n].sum(1))[:, None]).max(1)) / sd
    return np.round(
        np.column_stack(
            [
                np.asarray(sizes)[j] - count,
                center,
                g[:, -1],
                g[:, -2],
                g[:, -3],
                g[:, -4],
                outside,
                np.median(z, axis=1),
                np.max(variances, axis=0),
                ratios,
                peak,
                ag,
                ((scores == 0) & mask).sum(1),
                gs.sum(1) / count,
                np.maximum(0, gs - 0.9).sum(1),
                np.where(valid_ref, sd / ref, 0.0),
                (stats[0] - scores.mean(1)) / sd,
                np.full_like(center, n),
            ]
        ),
        8,
    )


@lru_cache(maxsize=8)
def packed(b, index):
    base, trees = rule.models()[str(b)][index]
    array = np.zeros((len(trees), max(map(len, trees)), 4))
    for i, t in enumerate(trees):
        array[i, : len(t)] = t
    return base, array


@njit(cache=True)
def evaluate(x, base, trees):
    result = np.full(len(x), base)
    for row in range(len(x)):
        for tree in trees:
            i = 0
            while tree[i, 0] >= 0:
                i = int(tree[i, 2] if x[row, int(tree[i, 0])] <= tree[i, 1] else tree[i, 3])
            result[row] += tree[i, 1]
    return result


def predict(f, observed, offsets, n, b, controls):
    prev, measured = observed
    result, info = prior.predict(f, prev, offsets, n, b, True)
    old = result["recall48"]
    bank = dict.fromkeys(MAIN + CONTROLS if controls else MAIN, old)
    ok, _, _, before = info[:4]
    if measured is None:
        return bank, (ok, before, before, ok, ok, ok, ok)
    if controls:
        bank["duet48"] = result["duet48"]
    stats = prev[0][0][0]
    point, B, W, P = stats
    x = features(*measured, f.sizes, stats, offsets, n, b)
    spread = x[:, rule.FIELDS.index("spread")]
    use = ok & (spread >= rule.MIN_SPREAD) & (spread <= rule.MAX_SPREAD)
    if not use.any():
        return bank, (ok, before, before, use, use, use, use)
    pred = evaluate(x, *packed(b, 0))
    score = 1 / (1 + np.exp(-evaluate(x, *packed(b, 1))))
    guard = use & (score >= rule.BUFFER)
    flag = np.where(use, score >= rule.ALARM, before)
    se = np.sqrt(np.maximum(B, P) + W)
    prior_cut = info[4] == 0.32 if b == 48 else np.zeros_like(use)
    floor = np.where(prior_cut & (pred <= 0), point - result["duet48"][1], 0.0)

    def interval(buffer, minimum):
        left, right = rule.margins(b, pred, buffer, se, minimum, np.maximum)
        return np.stack(
            (
                point,
                np.where(use, np.maximum(0.0, point - left), old[1]),
                np.where(use, np.minimum(100.0, point + right), old[2]),
            )
        )

    bank["recover48"] = interval(guard, floor)
    if controls:
        bank["no_buffer"] = interval(False, floor)
        bank["alarm_buffer"] = interval(flag, floor)
        bank["no_floor"] = interval(guard, 0.0)
    return bank, (ok, before, flag, use, guard, prior_cut, pred)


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
    ok, before, flag, use, guard, cut = (x.astype(bool) for x in info[:6])
    pred, k, full = info[6:]

    def hits(name):
        _, lo, hi = bank[name]
        return (lo <= truth) & (truth <= hi) & (hi > lo)

    duet, old, new, off, strict, no_floor = map(
        hits, ("duet48", "recall48", "recover48", "no_buffer", "alarm_buffer", "no_floor")
    )
    point, lo, hi = bank["recall48"]
    past = duet & (lo > truth)
    sparse = k <= 1
    missed = sparse & ~old
    lost = old & ~new
    # Positive signed errors denote an underestimate.
    sampling = truth - full
    reading = full - point

    def mean_sum(mask, error):
        return float(error[mask].sum())

    masks = {
        "eligible": ok,
        "model": use,
        "sparse": sparse,
        "before": before,
        "before_true": before & sparse,
        "applied": flag,
        "applied_true": flag & sparse,
        "protected": guard,
        "protected_quiet": guard & ~flag,
        "past": past,
        "past_cut": past & cut,
        "past_sparse": past & sparse,
        "past_negative": past & (pred <= 0),
        "past_restored": past & new,
        "past_no_floor": past & no_floor,
        "past_both": past & (sampling < 0) & (reading < 0),
        "past_sampling_over": past & (sampling < 0),
        "past_reading_over": past & (reading < 0),
        "past_sampling_alone": past & (-sampling > point - lo),
        "sparse_old": sparse & old,
        "sparse_new": sparse & new,
        "sparse_duet": sparse & duet,
        "sparse_off": sparse & off,
        "sparse_strict": sparse & strict,
        "sparse_no_floor": sparse & no_floor,
        "sparse_old_low": sparse & (lo > truth),
        "sparse_old_high": sparse & (hi < truth),
        "sparse_new_low": sparse & (bank["recover48"][1] > truth),
        "sparse_new_high": sparse & (bank["recover48"][2] < truth),
        "missed_before_quiet": missed & ~before,
        "missed_before_alert": missed & before,
        "missed_both": missed & (sampling > 0) & (reading > 0),
        "missed_sampling_under": missed & (sampling > 0),
        "missed_sampling_alone": missed & (sampling > hi - point),
        "missed_reading_under": missed & (reading > 0),
        "sparse_saved": missed & new,
        "sparse_saved_quiet": missed & new & ~before,
        "sparse_lost": lost & sparse,
        "sparse_buffer_only": sparse & new & ~strict,
        "buffer_only": new & ~strict,
        "floor_only": new & ~no_floor,
        "old_flag_hit": before & sparse & old,
        "old_quiet_hit": ~before & sparse & old,
        "old_extra": sparse & before & ~flag,
        "gained": ~old & new,
        "lost": lost,
        "new_low": lost & (bank["recover48"][1] > truth),
        "new_high": lost & (bank["recover48"][2] < truth),
    }
    return dict(
        trials=len(k),
        **{name: int(x.sum()) for name, x in masks.items()},
        past_sampling_sum=mean_sum(past, sampling),
        past_reading_sum=mean_sum(past, reading),
        missed_sampling_sum=mean_sum(missed, sampling),
        missed_reading_sum=mean_sum(missed, reading),
    )
