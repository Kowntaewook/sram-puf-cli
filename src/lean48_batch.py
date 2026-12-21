"""Paired original-scale replay. All historical inputs are independent of the target window."""

import numpy as np

import lean48 as rule
import native48_batch as previous
from order48_study import base

METHODS = ("band48", "native48", "lean48")
CONTROLS = ("carry", "difference", "full", "no_update", "front", "inner", "triple")
INTERIOR = tuple(rule.boot.PAIRS.index(pair) for pair in ((1, 4), (1, 7), (4, 7)))


def screen(src, slots=rule.SCREEN, *, force=False):
    # Keep the early return literal. Short boards never enter an all-pair average.
    rows = []
    for k, row in enumerate(src, 1):
        v = row[list(slots)]
        rows.append({"board": k, "pairs_pct": (v if force or v.max() < rule.THRESHOLD else row).tolist()})
    if force or slots != rule.SCREEN:
        return np.array([np.mean(r["pairs_pct"]) for r in rows]), sum(
            3 if len(r["pairs_pct"]) == 3 else 9 for r in rows
        )
    return unpack(rule.history(rows))


def unpack(ref):
    scores, n = ref
    return np.array([scores[k] for k in range(1, 346)]), n


def archive(src):
    return {
        "lean48": screen(src),
        "full": (src.mean(1), 9 * len(src)),
        "front": screen(src, (0, 1, 8)),
        "inner": screen(src, INTERIOR),
        "triple": screen(src, force=True),
    }


def features(p):
    rows = [rule.old.profile(row) for row in p]
    return tuple(np.asarray(x) for x in zip(*rows, strict=True))


def parts(profiles, ids):
    y, v, d = profiles
    votes = v[ids]
    counts = np.column_stack([(votes == j).sum(1) for j in range(9)])
    peak = counts.argmax(1)
    high = counts.max(1)
    flag = (3 * high >= ids.shape[1]) & ((counts == high[:, None]).sum(1) == 1)
    delta = np.where(flag[:, None], d[ids, peak[:, None]], 0)
    return y[ids] - delta, delta.mean(1), np.where(flag, peak + 1, 0)


def estimate(ref, ids, z, d):
    h = ref[ids]
    change = rule.UPDATE * np.clip(z - h, -rule.LIMIT, rule.LIMIT).mean(1)
    m = np.minimum(ref, 9) ** 2.5
    power = m[ids].mean(1) / max(1e-12, m.mean())
    mass = np.clip(ref - 5, 0, 2)
    high = mass[ids].mean(1) / mass.mean() if mass.mean() > 0 else power
    w = rule.MIX * np.minimum(1.0, power)
    shift = np.clip(d / np.maximum(0.1, power + w * (high - power)), 0, 1)
    return ref.mean() + change + shift, change


def check(p, a, c, t, k, history, obs, peak):
    n = base.PREFIX[t]
    reference = ({j: float(h) for j, h in enumerate(history[0], 1)}, history[1])
    data = {
        "prefix": [
            {
                "board": int(i) + 1,
                "pairs_pct": p[i].tolist(),
                "triple": [v + 1 for v in base.boot.TRIPLES[j]],
                "mismatches": 0,
            }
            for i, j in zip(a[:n], c[:n], strict=True)
        ],
        "continuation_pct": [
            float(p[i, list(base.boot.TRIPLE_PAIRS[j])].mean()) for i, j in zip(a[n:k], c[n:k], strict=True)
        ],
    }
    result = rule.calculate(data, len(p), t, k, reference=reference)
    if (result["record_peak"], result["union_boards"], result["records"], result["reference_records"]) != (
        peak,
        max(n, k),
        9 * n + 3 * max(0, k - n),
        history[1],
    ):
        raise ValueError("Live selection or charges changed.")
    np.testing.assert_allclose(
        [result[key] for key in ("verification_pct", "lower_pct", "upper_pct")], obs, rtol=0, atol=1e-10
    )


def evaluate(p, a, c, t, scheme, profiles, refs, *, stop=None):
    if a.min() < 0 or a.max() >= len(p) or a.shape[1] != 48:
        raise ValueError("Check the assignment.")
    d = previous.evaluate(p, a, c, t, scheme, stop=stop)
    if not d["active"].all():
        raise ValueError("Unvalidated source route.")
    n = base.PREFIX[t]
    ids = a[:, :n]
    z, delta, peak = parts(profiles, ids)
    if not np.array_equal(peak > 0, d["moved"]):
        raise ValueError("Vote mismatch.")
    h = refs["lean48"][0]
    val, change = estimate(h, ids, z, delta)
    old = d["obs"]["native48"]
    width = old[:, 2] - old[:, 1]
    lo = np.clip(val - width / 2, 0, 100 - width)
    hi = lo + width
    new = np.column_stack([np.clip(val, lo, hi), lo, hi])
    err = abs((hi - lo) - width)
    if err.max() > 1e-12 or not np.isfinite(new).all():
        raise ArithmeticError("Invalid fixed-width estimate.")
    paths = np.column_stack([d["ns"], peak])
    for j in np.unique(paths, axis=0, return_index=True)[1]:
        check(p, a[j], c[j], t, int(d["ns"][j]), refs["lean48"], new[j], int(peak[j]))
    d["obs"]["lean48"] = new
    d["controls"] = {
        "carry": np.full(len(a), h.mean()),
        "difference": h.mean() + (z - h[ids]).mean(1) + delta,
        "no_update": val - change,
        **{name: estimate(ref, ids, z, delta)[0] for name, (ref, _) in refs.items() if name != "lean48"},
    }
    d["width_change"] = err
    return d
