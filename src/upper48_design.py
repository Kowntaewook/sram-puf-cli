"""Paired calculations from the same observations. Reference ranks are scored afterwards."""

import numpy as np

import blend48_design as previous
import upper48 as rule


class Survey(previous.Survey):
    def calculate(self, pilots, labels, w, left, q, scores, noise, n, b):
        stats, profile = super().calculate(pilots, labels, w, left, q, scores, noise, n, b)
        if profile is None or b == self.N:
            return stats, profile, None
        x = np.column_stack((self.y[pilots], scores))
        a, c = (b - 1) // 2, b // 2
        ranks = np.partition(x, (a, c, b - 2, b - 1), axis=1)
        location = x.mean(1)
        sd = x.std(1, ddof=1)
        scale = np.where(sd > 0, sd, 1.0)
        order = [
            (v - location) / scale for v in (ranks[:, -1], ranks[:, -2], 0.5 * (ranks[:, a] + ranks[:, c]))
        ]
        return stats, profile, order


def endpoints(point, lo, hi):
    return np.stack((point, np.maximum(0.0, point - lo), np.minimum(100.0, point + hi)))


def predict(survey, observed, n, b, controls):
    stats, profile, order = observed
    point, B, _, P = stats
    widths = previous.radii(survey, stats, profile, n, b)
    h = widths["blend48"]
    result = {"blend48": endpoints(point, h, h)}
    result["no_guard"] = endpoints(point, widths["no_guard"], widths["no_guard"])
    ok = flag = np.zeros(len(h), dtype=bool)
    if order is None:
        result["upper48"] = result["blend48"]
        if controls:
            # No adjustment is possible on a census or without a group profile.
            result.update(no_alert=result["blend48"], equal_width=result["blend48"])
        return result, ok, flag
    ok = profile[2] & (P > 0)
    ratio = np.divide(B, P, out=np.zeros_like(P), where=P > 0)
    flag, left, right, extra = rule.factors(survey.N, n, b, ratio, profile[0], *order, ok)
    unguarded = np.where(ok, widths["no_guard"], h)
    out = endpoints(point, unguarded * (left - 0.15 * flag), h * (right + extra * flag))
    result["upper48"] = out
    if controls:
        result["no_alert"] = endpoints(point, unguarded * left, h * right)
        # Keep the exact final length, re-centre only as far as the domain permits.
        span = out[2] - out[1]
        lo = np.clip(point - span / 2, 0, 100 - span)
        result["equal_width"] = np.stack((point, lo, lo + span))
    return result, ok, flag


def draw(survey, ids, n, b, rng, controls):
    observed, (picks, _) = survey.draw(ids, n, b, rng, check=True)
    bank, ok, flag = predict(survey, observed, n, b, controls)
    if not controls:
        return bank, None
    # Evaluation only. This code cannot change the intervals or the live flag.
    scores = survey.y
    top = np.zeros(survey.N, dtype=np.int8)
    top[np.argsort(-scores, kind="stable")[: int(np.ceil(0.05 * survey.N))]] = 1
    count = top[survey.pilots[ids]].sum(1) + top[picks].sum(1)
    return bank, np.stack((ok, flag, count)).astype(np.int16)


def observed_counts(bank, evidence, truth, top_size):
    """One count per assignment for the confusion matrix and interval transitions."""
    ok, flag, count = evidence
    ok, flag = ok.astype(bool), flag.astype(bool)
    low = bank["blend48"][2] < truth
    high = bank["blend48"][1] > truth
    out = bank["upper48"]

    def hits(record):
        _, lo, hi = record
        return (lo <= truth) & (truth <= hi) & (lo < hi)

    old, new = hits(bank["blend48"]), hits(out)
    disabled = hits(bank["no_alert"])
    return {
        "trials": len(count),
        "eligible": int(ok.sum()),
        "alerts": int(flag.sum()),
        "sparse": int((ok & (count <= 1)).sum()),
        "true_alerts": int((flag & (count <= 1)).sum()),
        "none": int((ok & (count == 0)).sum()),
        "none_alerts": int((flag & (count == 0)).sum()),
        "old_upper_misses": int(low.sum()),
        "upper_alerts": int((low & flag).sum()),
        "old_lower_misses": int(high.sum()),
        "old_upper_no_top": int((low & (count == 0)).sum()),
        "old_lower_all_top": int((high & (count == top_size)).sum()),
        "upper_rescued": int((low & new).sum()),
        "rescued": int((~old & new).sum()),
        "lost": int((old & ~new).sum()),
        "alert_rescued": int((~disabled & new).sum()),
        "alert_lost": int((disabled & ~new).sum()),
    }
