"""Replay the live rule with a strict cut at the paid prefix."""

import numpy as np

import band48_batch as prior
import drift48_batch
import native48 as rule
from order48_study import base

METHODS = ("band48", "native48")
CONTROLS = ("reference", "unweighted")


def projection(p, ids, scheme):
    # Profiles are board-local. Only ids inside the reservation can be indexed.
    profiles = [rule.profile(row) for row in p]
    y = np.array([r[0] for r in profiles])[ids]
    v = np.array([r[1] for r in profiles])[ids]
    delta = np.array([r[2] for r in profiles])
    votes = np.column_stack([(v == j).sum(1) for j in range(9)])
    high = votes.max(1)
    peak = votes.argmax(1)
    flag = (3 * high >= ids.shape[1]) & ((votes == high[:, None]).sum(1) == 1)
    d = np.where(flag[:, None], delta[ids, peak[:, None]], 0)
    core = y - d
    use = (core > rule.LOW) & (core < rule.HIGH)
    mu, band, source, _ = rule.params(scheme)
    update = mu / band * ((core - band) * use).sum(1) / (rule.PSEUDO + use.sum(1))
    factor = source / np.maximum(1.0, (np.clip(core, 0, 9) ** 2.5).mean(1))
    effect = d.mean(1)
    point = mu + update + np.clip(factor * effect, 0, rule.MAX_DELTA)
    simple = mu + update + np.clip(effect, 0, rule.MAX_DELTA)
    return point, simple, flag


def check(p, a, c, t, k, scheme, obs, active, peak, sim):
    n = base.PREFIX[t]
    data = {
        "prefix": [
            {"pairs_pct": p[i].tolist(), "triple": [v + 1 for v in base.boot.TRIPLES[j]], "mismatches": 0}
            for i, j in zip(a[:n], c[:n], strict=True)
        ],
        "continuation_pct": [
            p[i, list(base.boot.TRIPLE_PAIRS[j])].mean().item() for i, j in zip(a[n:k], c[n:k], strict=True)
        ],
    }
    calc = rule.compressed if sim else rule.calculate
    out = calc(data, len(p), t, k, scheme=scheme)
    if (out["union_boards"], out["records"]) != (max(n, k), 9 * n + 3 * max(0, k - n)):
        raise ValueError("Changed invoice.")
    np.testing.assert_allclose(
        [out[f] for f in ("verification_pct", "lower_pct", "upper_pct")], obs, rtol=0, atol=1e-10
    )
    if out["native_used"] != active or bool(out.get("record_peak")) != peak:
        raise ValueError("Wrong live route.")


def evaluate(p, a, c, t, scheme, *, sim=False, stop=None):
    if len(p) != 345 or np.any(np.diff(np.sort(a, axis=1), axis=1) == 0):
        raise ValueError("Expected a sample without replacement from the historical panel.")
    d = prior.evaluate(p, a, c, t, scheme)
    ns = d["ns"]
    if stop is not None and not np.all(ns == stop):
        raise ValueError("Wrong conditional stop.")
    n = base.PREFIX[t]
    ids = a[:, :n]
    obs = d["obs"]
    before = obs["band48"]
    after = before.copy()
    moved = np.zeros(len(a), bool)
    if sim:
        active = d["band"] & ~d["median"]
        after[active, 0] += rule.params(scheme)[3] * (obs["order48"][active, 0] - before[active, 0])
    else:
        y = p.mean(1)[ids]
        se, core = drift48_batch.diagnostics(y)
        active = ~drift48_batch.rule.choose(se, core, n)
        if t == 0.2:
            active &= ~((ns == 36) & (se < prior.prev.rule.HISTORY_SE - prior.prev.rule.EPS))
        raw, simple, flag = projection(p, ids, scheme)
        moved = active & flag
        width = before[:, 2] - before[:, 1]
        lo = np.clip(raw - width / 2, 0, 100 - width)
        after[moved, 1] = lo[moved]
        after[moved, 2] = lo[moved] + width[moved]
        after[active, 0] = np.clip(raw, after[:, 1], after[:, 2])[active]
        # Point-only controls. Their intervals are not used for inference.
        d["reference"] = np.full(len(a), rule.params(scheme)[0])
        d["unweighted"] = np.where(
            active,
            np.where(moved, np.clip(simple, 0, 100), np.clip(simple, before[:, 1], before[:, 2])),
            before[:, 0],
        )
    if not np.isfinite(after).all() or not np.array_equal(after[~moved, 1:], before[~moved, 1:]):
        raise ArithmeticError("Unexpected endpoints.")
    change = (after[:, 2] - after[:, 1]) - (before[:, 2] - before[:, 1])
    if np.max(np.abs(change)) > 1e-12:
        raise ArithmeticError("Changed interval width.")
    if (np.maximum(ns, n) > 48).any():
        raise ArithmeticError("Exceeded the budget.")
    paths = np.column_stack([ns, active, moved, after[:, 0] == after[:, 1], after[:, 0] == after[:, 2]])
    for j in np.unique(paths, axis=0, return_index=True)[1]:
        check(p, a[j], c[j], t, int(ns[j]), scheme, after[j], active[j], moved[j], sim)
    return {
        "obs": {"band48": before, "native48": after, "order48": obs["order48"]},
        "ns": ns,
        "truth": d["truth"],
        "active": active,
        "moved": moved,
        "width_change": change,
        **({} if sim else {m: d[m] for m in CONTROLS}),
    }
