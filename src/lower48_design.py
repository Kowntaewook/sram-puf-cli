"""Compare lower margins at an identical point estimate and upper endpoint."""

import numpy as np

import lower48 as rule
import lower48_vector as vector
import risk48_design as prior

Survey = prior.Survey
MAIN = ("risk48", "lower48")
CONTROLS = ("limit48", "restore", "quiet_restore", "free_restore", "reduced")
BANDS = ("unprotected", "quiet", "alert")


def predict(f, obs, full, picks, col, n, b, controls):
    frozen, info = prior.predict(f, obs, full, picks, col, n, b, False)
    old = frozen["risk48"]
    bank = dict.fromkeys(MAIN + CONTROLS if controls else MAIN, old)
    if b != 48 or not info[2].any():
        return bank, info
    _, flag, use, guard, r, peak, q, se, floor, matched, _, _, p = info
    m, lo, hi = old
    features = vector.build(f, obs[1], full, picks, col, n, se)

    def adjust(reduced):
        low = rule.margin(
            n,
            p,
            r,
            peak,
            q,
            matched,
            m - lo,
            hi - m,
            se,
            floor,
            features.T,
            guard,
            np.minimum,
            np.maximum,
            np.where,
            reduced,
        )
        return np.stack((m, np.where(use, np.maximum(0.0, m - low), lo), hi))

    bank["lower48"] = adjust(False)
    if controls:
        bank["limit48"] = frozen["limit48"]
        earlier = bank["limit48"][1]
        for name, test in (
            ("restore", use),
            ("quiet_restore", guard & ~flag),
            ("free_restore", use & ~guard),
        ):
            bank[name] = np.stack((m, np.where(test, earlier, lo), hi))
        bank["reduced"] = adjust(True)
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
    se, floor, matched = info[7:10]
    k, whole = info[-2:]
    sparse = k <= 1
    m, lo, hi = bank["risk48"]
    base = bank["limit48"]
    new = bank["lower48"][1]
    past = (base[1] <= truth) & (base[2] >= truth) & (lo > truth)
    saved = (base[1] > truth) & (lo <= truth)
    loss = (lo <= truth) & (new > truth)
    gain = (lo > truth) & (new <= truth)
    sampling = whole - truth
    reading = m - whole
    masks = {
        "eligible": ok,
        "model": use,
        "sparse": sparse,
        "applied": flag,
        "applied_true": flag & sparse,
        "protected": guard,
        "past": past,
        "past_saved": saved,
        "past_restored": past & (new <= truth),
        "past_sparse": past & sparse,
        "past_both": past & (sampling > 0) & (reading > 0),
        "past_reading_alone": past & (reading > m - lo),
        "past_positive_match": past & (matched > 0),
        "past_floor": past & (m - truth <= np.maximum(0.57 * floor, 0.15 * se)),
        "gained": gain,
        "lost": loss,
        "sparse_gained": gain & sparse,
        "sparse_lost": loss & sparse,
        "upper_gained": (base[2] < truth) & (hi >= truth),
        "upper_lost": (base[2] >= truth) & (hi < truth),
    }
    counts = {"trials": len(m)}
    for name, (point, left, right) in bank.items():
        if not np.array_equal(point, m) or (name != "limit48" and not np.array_equal(hi, right)):
            raise ArithmeticError("Endpoint invariant failed")
        if not np.all((0 <= left) & (left <= point) & (point <= right) & (right <= 100) & (left < right)):
            raise ArithmeticError("Invalid interval")
        masks[name + "_low"] = left > truth
        masks[name + "_high"] = right < truth
        masks[name + "_sparse_low"] = sparse & (left > truth)
        masks[name + "_sparse_high"] = sparse & (right < truth)
        counts[name + "_sparse_width_sum"] = float((right[sparse] - left[sparse]).sum())
    for name, term in {
        "sampling": sampling,
        "reading": reading,
        "base_margin": m - base[1],
        "old_margin": m - lo,
        "new_margin": m - new,
    }.items():
        counts["past_" + name + "_sum"] = float(term[past].sum())
    for band, take in zip(BANDS, (~guard, guard & ~flag, guard & flag), strict=True):
        for name, value in (("all", take), ("sparse", sparse & take)):
            masks[band + "_" + name] = value
            for method in ("limit48", *MAIN):
                for side in ("low", "high"):
                    masks[band + "_" + method + "_" + name + "_" + side] = value & masks[method + "_" + side]
        for name in ("past", "past_saved", "past_restored", "gained", "lost"):
            masks[band + "_" + name] = take & masks[name]
        counts[band + "_prior_change_sum"] = float((base[1] - lo)[take].sum())
        counts[band + "_change_sum"] = float((lo - new)[take].sum())
    counts.update({k: int(v.sum()) for k, v in masks.items()})
    return counts
