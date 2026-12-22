"""Compare both policies to identical measured surveys before attaching hidden labels."""

import numpy as np

import equal48 as rule
import lower48_design as prior

Survey = prior.Survey
MAIN = ("lower48", *rule.MODES)
CONTROLS = ("risk48", "limit48", "low_only", "high_only", "compact_low", "compact_high")
BANDS = prior.BANDS
REFERENCE = ("limit48", "risk48", *MAIN)


def predict(f, obs, full, picks, col, n, b, controls):
    frozen, info = prior.predict(f, obs, full, picks, col, n, b, controls)
    old = frozen["lower48"]
    bank = dict.fromkeys(MAIN + CONTROLS if controls else MAIN, old)
    if b != 48 or not info[2].any():
        return bank, info
    _, _, use, guard, r, peak, q, se, floor, matched, _, _, p = info
    m, lo, hi = old
    z = prior.prior.extra.build(f, obs, full, picks, col, se, n)
    x = prior.prior.prior.model.features(*obs[1], f.sizes, obs[0][0][0][0], f.offsets[full], n, b)
    contrasts = prior.vector.build(f, obs[1], full, picks, col, n, se)
    proj = rule.projections(
        n, p, r, peak, q, matched, m - lo, hi - m, se, z.T, x.T, contrasts.T, np.minimum, np.maximum
    )
    for mode in rule.MODES:
        l, h = rule.margins(mode, proj, m - lo, hi - m, se, floor, guard, np.minimum, np.maximum, np.where)
        bank[mode] = np.stack(
            (m, np.where(use, np.maximum(0.0, m - l), lo), np.where(use, np.minimum(100.0, m + h), hi))
        )
    if controls:
        for name in ("risk48", "limit48"):
            bank[name] = frozen[name]
        for mode, left, right in (
            ("equal48", "low_only", "high_only"),
            ("compact", "compact_low", "compact_high"),
        ):
            bank[left] = np.stack((m, bank[mode][1], hi))
            bank[right] = np.stack((m, lo, bank[mode][2]))
    return bank, info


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
    k, whole = info[-2:]
    sparse = k <= 1
    m, lo, hi = bank["lower48"]
    masks = {
        "eligible": ok,
        "model": use,
        "sparse": sparse,
        "applied": flag,
        "applied_true": flag & sparse,
        "protected": guard,
    }
    totals = {"trials": len(m)}
    for name, (point, left, right) in bank.items():
        if not np.array_equal(point, m) or not np.all(
            (0 <= left) & (left <= m) & (m <= right) & (right <= 100) & (left < right)
        ):
            raise ArithmeticError("Point or endpoints changed outside the survey contract")
        masks[name + "_low"] = left > truth
        masks[name + "_high"] = right < truth
        masks[name + "_sparse_low"] = sparse & (left > truth)
        masks[name + "_sparse_high"] = sparse & (right < truth)
        totals[name + "_sparse_width_sum"] = float((right[sparse] - left[sparse]).sum())
    if not np.array_equal(bank["risk48"][2], hi):
        raise ArithmeticError("Wrong historical upper endpoint")
    for side, sign, base in (("low", 1, m - lo), ("high", -1, hi - m)):
        past = masks["lower48_" + side]
        sampling = sign * (whole - truth)
        reading = sign * (m - whole)
        masks[side + "_both"] = past & (sampling > 0) & (reading > 0)
        masks[side + "_sampling_alone"] = past & (sampling > base)
        masks[side + "_reading_alone"] = past & (reading > base)
        terms = {"sampling": sampling, "reading": reading, "margin": base}
        for mode in rule.MODES:
            current = masks[mode + "_" + side]
            saved = past & ~current
            lost = ~past & current
            masks[mode + "_saved_" + side] = saved
            masks[mode + "_lost_" + side] = lost
            masks[mode + "_sparse_saved_" + side] = sparse & saved
            masks[mode + "_sparse_lost_" + side] = sparse & lost
            terms[mode + "_margin"] = sign * (m - bank[mode][1 if sign > 0 else 2])
        for f, term in terms.items():
            totals[side + "_" + f + "_sum"] = float(term[past].sum())
    for b, take in zip(BANDS, (~guard, guard & ~flag, guard & flag), strict=True):
        masks[b + "_all"] = take
        masks[b + "_sparse"] = take & sparse
        for name in REFERENCE:
            for field in ("low", "high", "sparse_low", "sparse_high"):
                masks[b + "_" + name + "_" + field] = take & masks[name + "_" + field]
    totals.update({name: int(mask.sum()) for name, mask in masks.items()})
    return totals
