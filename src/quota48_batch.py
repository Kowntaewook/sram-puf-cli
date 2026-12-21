"""Replay the pilot rule. Only the evaluator sees all eligible boards."""

import numpy as np

import boot
import quota48 as rule
from selective48_study import metrics

CUTS = np.cumsum([0, *rule.SIZES])
TRIPLES = np.asarray(boot.TRIPLE_PAIRS)
STOPS = (24, 36, 48)


def pilots(rng, count, y, t):
    a = rng.integers(345, size=(count + count // 10 + 12, 3))
    ids = a[(np.diff(np.sort(a, axis=1), axis=1) != 0).all(1)][:count]
    if len(ids) != count:
        raise ValueError("Incomplete uniform sample.")
    s = y[ids].std(1, ddof=1)
    k = np.where(s <= t * np.sqrt(24), 24, np.where(s <= t * 6, 36, 48))
    close = np.flatnonzero(np.minimum(abs(s - t * np.sqrt(24)), abs(s - t * 6)) < 1e-10)
    for ix in close:
        k[ix] = rule.decide(y[ids[ix]].tolist(), t)
    return ids, k


def early(rng, y, t):
    need = {24: 6000, 36: 6000}
    out = {24: [], 36: []}
    for _ in range(200):
        if not any(need.values()):
            break
        ids, k = pilots(rng, 20000, y, t)
        for stop in need:
            hit = ids[k == stop][: need[stop]]
            out[stop].append(hit)
            need[stop] -= len(hit)
    if any(need.values()):
        raise ValueError("Incomplete conditional pilot sample.")
    return {s: np.vstack(rows) for s, rows in out.items()}


def paired_draw(y, x, ids, t, k, rng):
    # Independent random ranks per group, shared by the two candidate plans.
    n = rule.PREFIX[t]
    b = max(n, k)
    plans = {mode: rule.allocation(mode, n, b) for mode in rule.MODES}
    scores = {m: y[ids].sum(1) for m in plans}
    var = {m: np.zeros(len(ids)) for m in plans}
    sum_sd = np.zeros(len(ids))
    sum_var = np.zeros(len(ids))
    first = {m: [] for m in plans}
    for g, size in enumerate(rule.SIZES):
        start, end = CUTS[g : g + 2]
        pilot = ids - start
        row, col = np.nonzero((pilot >= 0) & (pilot < size))
        rem = size - np.bincount(row, minlength=len(ids))
        keys = rng.random((len(ids), size))
        keys[row, pilot[row, col]] = 2.0
        qmax = max(sum(plan[g]) for plan, h in plans.values())
        chosen = np.argsort(keys, axis=1)[:, :qmax] + start
        if np.any((chosen[:, :, None] == ids[:, None, :]).any(2)):
            raise ArithmeticError("Pilot reused.")
        draws = rng.integers(len(TRIPLES), size=chosen.shape)
        # Evaluator-only checks. The plan and sampled indices are already fixed.
        pop = y[start:end]
        noise = x[start:end].var(1)

        def residual(v, row=row, col=col, pilot=pilot):
            return v.sum() - np.bincount(row, weights=v[pilot[row, col]], minlength=len(ids))

        within = residual(noise) / rem
        between = (residual(pop**2) - residual(pop) ** 2 / rem) / (rem - 1)
        sum_sd += rem * np.sqrt(np.maximum(0, between))
        sum_var += rem * between
        for mode, (plan, h) in plans.items():
            a, c = plan[g]
            q = a + c
            long = y[chosen[:, :a]]
            tail = x[chosen[:, a:q], draws[:, a:q]]
            data = np.column_stack([long, tail])
            scores[mode] += rem * data.mean(1)
            first[mode].append(data[0].tolist())
            var[mode] += rem**2 * ((1 / q - 1 / rem) * between + c * within / q**2)
    # Post-hoc lower bound within this residual-mean design family only.
    # Allow fractional quotas, ignore triple noise and assume oracle dispersions.
    floor = np.maximum(0, sum_sd**2 / (b - 3) - sum_var) / 345**2
    results = {}
    for mode, (plan, h) in plans.items():
        point = scores[mode] / 345
        z = np.column_stack([point, np.maximum(0, point - h), np.minimum(100, point + h)])
        check = rule.estimate(ids[0].tolist(), y[ids[0]].tolist(), first[mode], t, mode)
        if (check["stop"], check["records"], check["union_boards"]) != (k, 9 * n + 3 * (b - n), b):
            raise ValueError("Live invoice mismatch.")
        np.testing.assert_allclose(
            [check[name] for name in ("verification_pct", "lower_pct", "upper_pct")], z[0], atol=1e-10, rtol=0
        )
        if np.any(var[mode] / 345**2 + 1e-10 < floor):
            raise ArithmeticError("Conditional variance below its analytic bound.")
        results[mode] = (z, var[mode] / 345**2, floor)
    return results


def replay(i, p, t, scenario):
    phase = "raw" if i < 20 else ("held" if i < 22 else "extra")
    tags = {"phase": phase, "scenario": scenario, "target": t}
    offset = 100 * i + sorted(rule.PREFIX).index(t)
    natural = np.random.default_rng(58007001 + offset)
    conditional = np.random.default_rng(59007001 + offset)
    y = p.mean(1)
    x = p[:, TRIPLES].mean(2)
    np.testing.assert_allclose(x.mean(1), y, rtol=0, atol=1e-10)
    truth = y.mean()
    ids, stops = pilots(natural, 20000, y, t)
    n = rule.PREFIX[t]
    paid = np.maximum(stops, n)
    bill = {
        **tags,
        "boards": paid.mean(),
        "records": (9 * n + 3 * (paid - n)).mean(),
        "peak": paid.max(),
        **{f"stop{k}": int((stops == k).sum()) for k in STOPS},
    }
    if paid.max() > 48:
        raise ValueError("Cap exceeded.")
    sample = early(conditional, y, t)
    observed = {m: [] for m in rule.MODES}
    rows = []
    precision = []

    def score(m, z, var, floor, k):
        if len(z) < 3000:
            raise ValueError("Too few assignments.")
        r = metrics(z, truth, k, method=m, **tags)
        e = z[:, 0] - truth
        rows.append(r)
        precision.append(
            dict(
                **tags,
                method=m,
                stop=k,
                trials=len(z),
                bias_pp=e.mean(),
                mcse_pp=e.std(ddof=1) / np.sqrt(len(z)),
                optimistic_rmse_pp=np.sqrt(floor.mean()),
                analytic_rmse_pp=np.sqrt(var.mean()),
                observed_rmse_pp=r["rmse_pp"],
            )
        )

    for k in STOPS:
        ordinary = paired_draw(y, x, ids[stops == k], t, k, natural)
        main = ordinary if k == 48 else paired_draw(y, x, sample[k], t, k, conditional)
        for m in rule.MODES:
            observed[m].append(ordinary[m])
            score(m, *main[m], k)
    for m in rule.MODES:
        score(
            m,
            np.vstack([r[0] for r in observed[m]]),
            np.concatenate([r[1] for r in observed[m]]),
            np.concatenate([r[2] for r in observed[m]]),
            "all",
        )
    return rows, precision, bill


def merged_stop(i, p):
    """Supplement. At target 0.2 both early decisions pay for 36 boards."""
    rng = np.random.default_rng(60007001 + i)
    y = p.mean(1)
    x = p[:, TRIPLES].mean(2)
    parts = []
    need = 6000
    for _ in range(200):
        ids, k = pilots(rng, 20000, y, 0.2)
        part = ids[k <= 36][:need]
        parts.append(part)
        need -= len(part)
        if not need:
            break
    if need:
        raise ValueError("Insufficient paid-36 draws.")
    ids = np.vstack(parts)
    sd = y[ids].std(1, ddof=1)
    early_mask = sd <= (0.2 * np.sqrt(24))
    for ix in np.flatnonzero(abs(sd - 0.2 * np.sqrt(24)) < 1e-10):
        early_mask[ix] = rule.decide(y[ids[ix]].tolist(), 0.2) == 24
    slices = [
        paired_draw(y, x, ids[ix], 0.2, k, rng) for ix, k in ((early_mask, 24), (~early_mask, 36)) if ix.any()
    ]
    return {m: metrics(np.vstack([r[m][0] for r in slices]), y.mean(), 36, method=m) for m in rule.MODES}
