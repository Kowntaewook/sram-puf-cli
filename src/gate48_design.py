"""Paired interval and detector audit. Only draw() sees unmeasured ranks."""

import numpy as np

import gate48 as rule
import upper48_design as prior

Survey = prior.Survey
MAIN = ("upper48", "gate48")
CONTROLS = ("no_alert", "gate_only", "cuts_only")


def predict(survey, observed, n, b, controls):
    previous, ok, raw = prior.predict(survey, observed, n, b, True)
    old, off = previous["upper48"], previous["no_alert"]
    gated = old if b in rule.ENABLED else off
    order = observed[2]
    applied, dl, du = rule.adjustments(b, order[2] if order is not None else 0.0, raw, ok)

    def trim(interval):
        point, lo, hi = interval
        return np.stack((point, lo + dl * (point - lo), hi - du * (hi - point)))

    result = {"upper48": old, "gate48": trim(gated)}
    if controls:
        result.update(no_alert=off, gate_only=gated, cuts_only=trim(old))
    return result, ok, raw, applied


def draw(survey, ids, n, b, rng, controls):
    observed, (picks, _) = survey.draw(ids, n, b, rng, check=True)
    bank, ok, raw, applied = predict(survey, observed, n, b, controls)
    if not controls:
        return bank, None
    # Diagnostic labels only, after all five predictions are fixed.
    top = np.zeros(survey.N, dtype=np.int8)
    top[np.argsort(-survey.y, kind="stable")[: int(np.ceil(0.05 * survey.N))]] = 1
    count = top[survey.pilots[ids]].sum(1) + top[picks].sum(1)
    return bank, np.stack((ok, raw, applied, count)).astype(np.int16)


def observed_counts(bank, evidence, truth, top_size):
    ok, raw, applied, count = evidence
    ok, raw, applied = (v.astype(bool) for v in (ok, raw, applied))

    def hit(m):
        _, lo, hi = bank[m]
        return (lo < hi) & (lo <= truth) & (truth <= hi)

    off, old, gate, new = [hit(m) for m in ("no_alert", "upper48", "gate_only", "gate48")]
    sparse = ok & (count <= 1)
    lost = off & ~old
    rescued = ~off & old
    if np.any(lost & (bank["upper48"][1] <= truth)) or np.any(rescued & (bank["no_alert"][2] >= truth)):
        raise ArithmeticError("Unexpected direction of the old alert")
    if np.any(new & ~gate) or np.any(raw & (new != gate)):
        raise ArithmeticError("Cuts must only shrink intervals on quiet draws")
    events = {
        "eligible": ok,
        "sparse": sparse,
        "raw": raw,
        "raw_true": raw & sparse,
        "applied": applied,
        "applied_true": applied & sparse,
        "alert_rescued": rescued,
        "alert_lost": lost,
        "lost_sparse": lost & sparse,
        "lost_all_top": lost & (count == top_size),
        "rescued_sparse": rescued & sparse,
        "restored": lost & new,
        "forgone": rescued & ~new,
        "cut_low": gate & ~new & (bank["gate48"][1] > truth),
        "cut_high": gate & ~new & (bank["gate48"][2] < truth),
        "gained": ~old & new,
        "lost": old & ~new,
    }
    return dict(trials=len(count), **{name: int(values.sum()) for name, values in events.items()})
