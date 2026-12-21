"""Paired sampling and evaluator-only checks for block48."""

import numpy as np

import block48 as rule
import quota48_batch as baseline
from order48_study import prev
from selective48_study import metrics

STOPS = baseline.STOPS
ALL = rule.MODES


def paid36(i, y, repeat):
    rng = np.random.default_rng(60007001 + 3000000 * repeat + i)
    chunks = []
    need = 6000
    for _ in range(200):
        ids, k = baseline.pilots(rng, 20000, y, 0.2)
        use = ids[k <= 36][:need]
        chunks.append(use)
        need -= len(use)
        if not need:
            return np.vstack(chunks)
    raise ValueError("Insufficient paid-36 assignments.")


def slots(counts, rem):
    """Vectorize the deterministic move of an excess slot to the largest free pool."""
    size = len(rem)
    full = np.broadcast_to(np.array([p[0] for p in counts])[:, None], (size, len(rem[0]))).copy()
    short = np.broadcast_to(np.array([p[1] for p in counts])[:, None], full.shape).copy()
    free = rem - full - short
    if np.any(free < 0):
        for j in range(size):
            while len(ix := np.flatnonzero(free[j] < 0)):
                dest = free[:, ix].argmax(0)
                if np.any(free[dest, ix] <= 0):
                    raise ArithmeticError("Insufficient capacity.")
                delta = (short[j, ix] > 0).astype(int)
                full[j, ix] -= 1 - delta
                full[dest, ix] += 1 - delta
                short[j, ix] -= delta
                short[dest, ix] += delta
                free[j, ix] += 1
                free[dest, ix] -= 1
    if np.any((full + short == 0) != (rem == 0)):
        raise ArithmeticError("Residual subgroup omitted.")
    return full, short


def contribution(ids, counts, keys, triples, y, x, w):
    # Rank only the eligible boards. Unused slots are never scored.
    selected = [keys[:, block] for block in ids]
    remaining = np.array([(part < 1).sum(1) for part in selected])
    full, short = slots(counts, remaining)
    points = np.zeros(len(keys))
    between = np.zeros_like(points)
    noise = np.zeros_like(points)
    for group, ranks, m, a, c in zip(ids, selected, remaining, full, short, strict=True):
        group = np.asarray(group)
        q = a + c
        denom = np.maximum(q, 1)
        if np.any(q > m):
            raise ArithmeticError("Pilot reused.")
        col = np.arange(q.max())
        take = np.argsort(ranks, axis=1)[:, : len(col)]
        row, col_ix = np.nonzero(col < q[:, None])
        selected_ids = group[take[row, col_ix]]
        use_short = col_ix >= a[row]
        scores = np.empty(len(selected_ids))
        scores[~use_short] = y[selected_ids[~use_short]]
        sr = row[use_short]
        sid = selected_ids[use_short]
        scores[use_short] = x[sid, triples[sr, sid]]
        points += m * np.bincount(row, weights=scores, minlength=len(keys)) / denom

        # Evaluator only. Board inclusion and triple positions are fixed above.
        pi, pj = np.nonzero(ranks >= 1)

        def residual(values, indices=group, ri=pi, ci=pj):
            v = values[indices]
            return v.sum() - np.bincount(ri, weights=v[ci], minlength=len(keys))

        sm = np.maximum(m, 1)
        ss = np.maximum(0, residual(y * y) - residual(y) ** 2 / sm)
        between += m * (m - q) * ss / (denom * np.maximum(m - 1, 1))
        noise += m * c * np.maximum(0, residual(w)) / denom**2
    return points, between, noise


def draw(y, x, w, pilots, t, k, rng, methods):
    n = rule.old.PREFIX[t]
    b = max(n, k)
    specs = {m: rule.allocation(m, n, b)[0] for m in methods}
    total = {m: y[pilots].sum(1) for m in methods}
    between = {m: np.zeros(len(pilots)) for m in methods}
    noise = {m: np.zeros(len(pilots)) for m in methods}
    keys = rng.random((len(pilots), 345))
    keys[np.arange(len(pilots))[:, None], pilots] = 2.0
    triples = rng.integers(84, size=keys.shape, dtype=np.uint8)
    for g in range(len(rule.PARTS)):
        computed = {}
        for m in methods:
            spec = specs[m][g]
            if spec not in computed:
                split, counts = spec
                computed[spec] = contribution(rule.groups(g, split), counts, keys, triples, y, x, w)
            value, sv, wv = computed[spec]
            total[m] += value
            between[m] += sv
            noise[m] += wv
    return {m: np.column_stack([total[m] / 345, between[m] / 345**2, noise[m] / 345**2]) for m in methods}


def evaluate(arrays, t, k, truth, tag, view):
    n = rule.old.PREFIX[t]
    b = max(n, k) if k != "all" else None
    size = len(arrays["quota48"])
    if size < 3000:
        raise ValueError("Short replay.")
    phase_size = 20 if tag["phase"] == "raw" else 2
    factor = {"natural": 4, "stops": 12, "paid": 11}[view]
    result = []
    err = arrays["quota48"][:, 0] - truth
    for m, values in arrays.items():
        point, sv, wv, h = values.T
        obs = np.column_stack([point, np.maximum(0, point - h), np.minimum(100, point + h)])
        r = metrics(obs, truth, k, method=m, **tag)
        r["low_pct"] = max(0.0, prev.lower(r["hits"], size, phase_size * factor))
        r["deficit_pp"] = max(0.0, 95 - r["coverage_pct"])
        r["paid"] = b if b is not None else "all"
        result.append(r)
    new = arrays["block48"]
    e = new[:, 0] - truth
    delta = e**2 - err**2
    audit = {
        **tag,
        "group": view,
        "stop": k,
        "trials": size,
        "mse_delta": delta.mean(),
        "delta_se": delta.std(ddof=1) / np.sqrt(size),
    }
    for m, label in (("quota48", "old"), ("block48", "new")):
        point, sv, wv, h = arrays[m].T
        err = point - truth
        audit.update(
            {
                label + "_between": sv.mean(),
                label + "_short": wv.mean(),
                label + "_predicted_pp": np.sqrt((sv + wv).mean()),
                label + "_rmse_pp": np.sqrt((err**2).mean()),
                label + "_bias_pp": err.mean(),
                label + "_mcse_pp": err.std(ddof=1) / np.sqrt(size),
            }
        )
    return result, audit


def replay(i, p, t, scenario, repeat=0, permutation=0):
    phase = "raw" if i < 20 else ("held" if i < 22 else "extra")
    tag = {"phase": phase, "scenario": scenario, "target": t, "repeat": repeat}
    offset = 100 * i + sorted(rule.old.PREFIX).index(t)
    natural = np.random.default_rng(58007001 + 3000000 * repeat + offset)
    early = np.random.default_rng(59007001 + 3000000 * repeat + offset)
    rng = np.random.default_rng([64007001, repeat, offset, permutation])
    y = p.mean(1)
    x = p[:, baseline.TRIPLES].mean(2)
    w = x.var(1)
    np.testing.assert_allclose(x.mean(1), y, rtol=0, atol=1e-10)
    truth = y.mean()
    ids, stops = baseline.pilots(natural, 20000, y, t)
    conditional = baseline.early(early, y, t)
    n = rule.old.PREFIX[t]
    paid = np.maximum(n, stops)
    cost = {
        **tag,
        "peak": paid.max(),
        "boards": paid.mean(),
        "records": (9 * n + 3 * (paid - n)).mean(),
        **{f"stop{k}": int((stops == k).sum()) for k in STOPS},
        **{f"paid{k}": int((paid == k).sum()) for k in (24, 30, 36, 48)},
    }
    if paid.max() > 48:
        raise ValueError("Cap exceeded.")
    methods = ("block48", "quota48") if permutation or repeat else ALL

    def sample(selected, k):
        data = draw(y, x, w, selected, t, k, rng, methods)
        return {
            m: np.column_stack([r, np.full(len(r), rule.allocation(m, n, max(n, k))[1])])
            for m, r in data.items()
        }

    rows = []
    actual = []
    checks = []
    ordinary = {m: [] for m in methods}
    for k in STOPS:
        base = sample(ids[stops == k], k)
        for m in methods:
            ordinary[m].append(base[m])
        z = base if k == 48 else sample(conditional[k], k)
        results, check = evaluate(z, t, k, truth, tag, "stops")
        rows.extend(results)
        checks.append(check)
        if (t, k) == (0.2, 24):
            continue
        if (t, k) == (0.2, 36):
            z = sample(paid36(i, y, repeat), 36)
        results, check = evaluate(z, t, max(k, n), truth, tag, "paid")
        actual.extend(results)
        checks.append(check)
    results, check = evaluate(
        {m: np.vstack(batch) for m, batch in ordinary.items()}, t, "all", truth, tag, "natural"
    )
    rows.extend(results)
    checks.append(check)
    return rows, actual, checks, cost
