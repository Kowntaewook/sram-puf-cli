"""Paired predictions from paid observations, followed by a separate rank audit."""

import numpy as np

import duet48_design as prior
import recall48 as rule

MAIN = ("duet48", "recall48")
CONTROLS = ("gate48", "alert_only", "trim_only")


class Survey(prior.Survey):
    def calculate(self, pilots, labels, w, left, q, scores, noise, n, b):
        observed = super().calculate(pilots, labels, w, left, q, scores, noise, n, b)
        if observed[1] is None:
            return observed, None
        x = np.column_stack([self.y[pilots], scores])
        groups = np.column_stack([self.labels[pilots], labels])
        variances = []
        for j in range(len(self.sizes)):
            mask = groups == j
            count = mask.sum(1)
            mean = (x * mask).sum(1) / count
            variances.append((((x - mean[:, None]) ** 2) * mask).sum(1) / np.maximum(count - 1, 1))
        j = np.argmax(variances, axis=0)
        mask = groups == j[:, None]
        count = mask.sum(1)
        center = (x * mask).sum(1) / count
        second = np.partition(np.where(mask, x, 0.0), -2, axis=1)[:, -2]
        avg, sd = x.mean(1), x.std(1, ddof=1)
        sd = np.where(sd > 0, sd, 1.0)
        return observed, (np.asarray(self.sizes)[j] - count, (center - avg) / sd, (second - avg) / sd)


def predict(survey, observed, offsets, n, b, controls):
    obs, tail = observed
    prior_bank, info = prior.predict(survey, obs, offsets, n, b, True)
    old = prior_bank["duet48"]
    bank = {"duet48": old, "recall48": old}
    if controls:
        bank.update(gate48=prior_bank["gate48"], alert_only=old, trim_only=old)
    if tail is None:
        return bank, (*info, info[2])
    ok, raw, before, old_lower, old_upper, share, peak, _, mid = info
    _, between, _, pool = obs[0][0]
    ratio = np.divide(between, pool, out=np.zeros_like(pool), where=pool > 0)
    room, flag, dl, du = rule.policy(
        before, *tail, mid, ratio, old_lower, ok, lambda x: np.clip(x, 0, 0.35), np.maximum
    )
    point, lo, hi = prior_bank["gate_only"]
    # Only the new methods use the tolerance at the inherited median boundary.
    # If a visible 0.8-radius margin was already clipped it remains clipped.
    edge = ok & (mid < 0.1) & (mid >= 0.1 - rule.TOL)
    hi = np.where(edge, np.minimum(100.0, point + (hi - point) / 0.8), hi)

    def interval(lower, upper, add):
        return np.stack(
            (point, lo + lower * (point - lo), np.minimum(100.0, hi - upper * (hi - point) + add))
        )

    addition = rule.BONUS * flag * (hi - point)
    bank["recall48"] = interval(dl, du, addition)
    if controls:
        bank["alert_only"] = interval(old_lower, old_upper, addition)
        bank["trim_only"] = interval(dl, du, before * (prior_bank["upper48"][2] - hi))
    return bank, (ok, raw, before, flag, dl, du, share, peak, mid, room, tail[1], tail[2], ratio)


def draw(survey, ids, n, b, rng, controls):
    observed, (picks, _) = survey.draw(ids, n, b, rng, check=True)
    offsets = None
    if observed[1] is not None:
        full = np.column_stack([survey.pilots[ids], picks[:, : n - 3]])
        offsets = survey.offsets[full]
    bank, info = predict(survey, observed, offsets, n, b, controls)
    if not controls:
        return bank, None
    # Only the evaluation label uses unseen full-frame scores.
    top = np.zeros(survey.N, dtype=np.int8)
    top[np.argsort(-survey.y, kind="stable")[: int(np.ceil(0.05 * survey.N))]] = 1
    count = top[survey.pilots[ids]].sum(1) + top[picks].sum(1)
    return bank, np.stack((*info, count))


def observed_counts(bank, info, truth):
    def hit(m):
        _, lo, hi = bank[m]
        return (lo <= truth) & (truth <= hi) & (lo < hi)

    gate, old, new, alert, trim = map(hit, ("gate48", "duet48", "recall48", "alert_only", "trim_only"))
    ok, raw, before, flag = (a.astype(bool) for a in info[:4])
    sparse = ok & (info[-1] <= 1)
    old_loss = gate & ~old
    upper = old_loss & (bank["duet48"][2] < truth)
    lower = old_loss & (bank["duet48"][1] > truth)
    lost = old & ~new
    full = len(info) > 5
    if full:
        dl, du, share, peak, mid, room, _center, second, ratio = info[4:-1]
        room = room.astype(bool)
    else:
        dl = du = share = peak = mid = second = ratio = np.zeros(len(ok))
        room = np.zeros_like(ok)
    # The rejection chain is ordered. Intersecting reasons are counted only once.
    passed = raw & (share >= 0.55 - rule.TOL)
    data = {
        "eligible": ok,
        "sparse": sparse,
        "raw": raw,
        "before": before,
        "before_true": before & sparse,
        "applied": flag,
        "applied_true": flag & sparse,
        "dropped": before & ~flag,
        "dropped_true": before & ~flag & sparse,
        "reject_raw": sparse & ~raw & full,
        "reject_share": sparse & raw & ~passed & full,
        "reject_peak": sparse & passed & (peak < 0.2 - rule.TOL) & full,
        "reject_room": sparse & ~room & full,
        "extra_second": flag & ~before & (second < 0.4 - rule.TOL),
        "extra_center": flag & ~before & (second >= 0.4 - rule.TOL),
        "old_upper": upper,
        "old_lower": lower,
        "upper_sparse": upper & sparse,
        "upper_raw": upper & raw,
        "upper_before": upper & before,
        "upper_applied": upper & flag,
        "upper_small_peak": upper & (peak < 0.15 - rule.TOL),
        "new_upper_miss": bank["recall48"][2] < truth,
        "new_lower_miss": bank["recall48"][1] > truth,
        "old_upper_miss": bank["duet48"][2] < truth,
        "old_lower_miss": bank["duet48"][1] > truth,
        "new_true_second": flag & ~before & sparse & (second < 0.40 - rule.TOL),
        "new_true_center": flag & ~before & sparse & (second >= 0.40 - rule.TOL),
        "new_upper_only": ~old & new & (bank["duet48"][2] < truth),
        "old_loss_still": old_loss & ~new,
        "upper_plateau": upper & (mid >= 0.1 - rule.TOL),
        "upper_ramp": upper & (mid < 0.1 - rule.TOL),
        "upper_restored": upper & new,
        "lower_restored": lower & new,
        "upper_alert_only": upper & alert,
        "upper_trim_only": upper & trim,
        "gained": ~old & new,
        "lost": lost,
        "new_high": lost & (bank["recall48"][2] < truth),
        "new_low": lost & (bank["recall48"][1] > truth),
        "lost_sparse": lost & sparse,
        "lost_stronger": lost & (dl > 0.2),
        "lost_low_ratio": lost & (ratio < 0.7 - rule.TOL),
        "alert_gained": ~old & alert,
        "alert_lost": old & ~alert,
        "after_trim_gained": ~trim & new,
        "after_trim_lost": trim & ~new,
        "upper_cut": du > 0,
        "lower_cut": dl > 0,
        "still_sparse": sparse & ~flag,
        "sparse_both": upper & sparse & flag,
    }
    return dict(trials=len(ok), **{k: int(x.sum()) for k, x in data.items()})
