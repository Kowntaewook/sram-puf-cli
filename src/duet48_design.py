"""Use measured rows only for both decisions. Post-prediction labels are collected separately."""

import numpy as np

import duet48 as rule
import gate48_design as prior

MAIN = ("gate48", "duet48")
CONTROLS = ("upper48", "gate_only", "alert_only", "trim_only")


class Survey(prior.Survey):
    def __init__(self, data, sizes):
        super().__init__(data, sizes)
        # Per-device cache. Only indices with nine paid observations are read.
        self.offsets = np.stack([data[:, idx].mean(1) for idx in rule.INDEX], axis=1) - self.y[:, None]

    def calculate(self, pilots, labels, w, left, q, scores, noise, n, b):
        obs = super().calculate(pilots, labels, w, left, q, scores, noise, n, b)
        if b != 48 or obs[2] is None:
            return obs, None
        data = np.column_stack((self.y[pilots], scores))
        groups = np.column_stack((self.labels[pilots], labels))
        centered = data - data.mean(1)[:, None]
        total = (centered**2).sum(1)
        between = sum(
            ((centered * (groups == j)).sum(1) ** 2) / (groups == j).sum(1) for j in range(len(self.sizes))
        )
        share = between / np.where(total > 0, total, 1.0)
        sd = scores.std(1, ddof=1)
        return obs, (share, sd)


def diagnostics(profile, offsets):
    share, sd = profile
    avg = offsets.mean(1)
    peak = avg.max(1)
    positive = (offsets > rule.TOL).mean(1)
    agreement = np.where(peak[:, None] - avg <= rule.TOL, positive, 0.0).max(1)
    return share, peak / np.where(sd > 0, sd, 1.0), agreement


def predict(survey, observed, offsets, n, b, controls):
    obs, profile = observed
    bank, ok, raw, applied = prior.predict(survey, obs, n, b, True)
    old = bank["gate48"]
    result = {"gate48": old, "duet48": old}
    if controls:
        result.update(upper48=bank["upper48"], gate_only=bank["gate_only"], alert_only=old, trim_only=old)
    if profile is None:
        return result, (ok, raw, applied)
    share, peak, agreement = diagnostics(profile, offsets)
    _enabled, flag, dl, du = rule.policy(
        raw, share, peak, agreement, obs[2][2], ok, lambda x: np.clip(x, 0, 0.25)
    )
    point, lo, hi = bank["gate_only"]
    add = flag * (bank["upper48"][2] - hi)
    low = lo + dl * (point - lo)
    high = hi - du * (hi - point)
    result["duet48"] = np.stack((point, low, high + add))
    if controls:
        result["alert_only"] = np.stack((point, old[1], old[2] + add))
        result["trim_only"] = np.stack((point, low, high))
    return result, (ok, raw, flag, dl, du, share, peak, agreement, obs[2][2])


def draw(survey, ids, n, b, rng, controls):
    observed, (picks, _) = survey.draw(ids, n, b, rng, check=True)
    full = np.column_stack([survey.pilots[ids], picks[:, : n - 3]])
    offsets = survey.offsets[full] if observed[1] is not None else None
    bank, info = predict(survey, observed, offsets, n, b, controls)
    if not controls:
        return bank, None
    # Full frame ranks are strictly evaluation-only.
    top = np.zeros(survey.N, dtype=np.int8)
    top[np.argsort(-survey.y, kind="stable")[: int(np.ceil(0.05 * survey.N))]] = 1
    count = top[survey.pilots[ids]].sum(1) + top[picks].sum(1)
    return bank, np.stack((*info, count))


def observed_counts(bank, info, truth, top_size):
    def hits(method):
        _, lo, hi = bank[method]
        return (lo <= truth) & (truth <= hi) & (hi > lo)

    ok, raw, flag = (x.astype(bool) for x in info[:3])
    count = info[-1]
    old, new, off, upper, alert, trim = map(
        hits, ("gate48", "duet48", "gate_only", "upper48", "alert_only", "trim_only")
    )
    if len(info) > 4:
        dl, du, share, peak, agreement, mid = info[3:-1]
        before = np.zeros_like(raw)
    else:
        dl = du = share = peak = agreement = mid = np.zeros(len(raw))
        before = flag
    original_loss = off & ~old & ~raw
    lower = original_loss & (bank["gate48"][1] > truth)
    higher = original_loss & (bank["gate48"][2] < truth)
    if np.any(original_loss != (lower | higher)):
        raise ArithmeticError("Ambiguous original loss")
    sparse = ok & (count <= 1)
    masks = {
        "eligible": ok,
        "sparse": sparse,
        "raw": raw,
        "before": before,
        "before_true": before & sparse,
        "applied": flag,
        "applied_true": flag & sparse,
        "overlap": flag & ((dl > 0) | (du > 0)),
        "lower_cut": dl > 0,
        "upper_cut": du > 0,
        "cut_low": lower,
        "cut_high": higher,
        "low_restored": lower & new,
        "high_restored": higher & new,
        "low_all_top": lower & (count == top_size),
        "high_sparse": higher & sparse,
        "low_strong": lower & (peak >= 0.25 - rule.TOL),
        "high_boundary": higher & (mid >= 0.075),
        "prior_loss": off & ~upper,
        "prior_preserved": off & ~upper & new,
        "alert_help": ~old & alert,
        "alert_after_trim": ~trim & new,
        "gained": ~old & new,
        "lost": old & ~new,
        "new_low": old & ~new & (bank["duet48"][1] > truth),
        "new_high": old & ~new & (bank["duet48"][2] < truth),
    }
    return dict(
        trials=len(raw),
        **{name: int(x.sum()) for name, x in masks.items()},
        share_mean=float(share.mean()),
        peak_mean=float(peak.mean()),
        agreement_mean=float(agreement.mean()),
    )
