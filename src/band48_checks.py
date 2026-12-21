"""Diagnostics evaluated after prediction, including natural-bias Monte Carlo error."""

import numpy as np

import band48 as rule
from band48_batch import METHODS, evaluate, old


def reproduce(tables, frames, draw):
    ref = {(r["scenario"], r["method"], r["stop"]): r for r in rule.prior.read("precision")}
    for i, (name, frame) in enumerate(zip(old.NAMES, frames[:4], strict=True)):
        p = old.prev.previous.compress(frame)
        scheme = old.source(name)
        chunks = []
        extrema = []
        y = p.mean(1)
        for seed in [32007001, 33007001] if i < 2 else [34007001]:
            a, b = old.old.draw_block(p, seed)
            u, v, _ = draw(p, seed + 999 + 1000 * (i % 2))
            extrema.append((y[a[:, :36]].max(1), y[u[:, :36]].max(1)))
            chunks.append((old.measure(p, a, b, 0.2, scheme), old.measure(p, u, v, 0.2, scheme, True)))
        d, r = (old.combine(cols) for cols in zip(*chunks, strict=True))
        for sample, k in ((d, "all"), (d, 24), (r, 36)):
            for m in old.MAIN:
                saved = ref.pop((name, m, str(k)))
                actual = old.cell(sample, m, k)
                for key in ("trials", "hits", "bias_pp", "rmse_pp", "width_pp"):
                    if abs(float(saved[key]) - actual[key]) > 1e-10:
                        raise ArithmeticError("Archived comparison changed.")
        err = r["obs"]["order48"][:, 0] - r["truth"]
        joint = r["obs"]["joint"][:, 0] - r["truth"]
        var_gap = err.var() - joint.var()
        bias_gap = err.mean() ** 2 - joint.mean() ** 2
        diff = (err**2 - joint**2).mean()
        np.testing.assert_allclose(var_gap + bias_gap, diff, atol=1e-13, rtol=0)
        uniform_top, rare_top = (np.concatenate(parts) for parts in zip(*extrema, strict=True))
        row = {
            "scenario": name,
            "scheme": scheme,
            "trials": len(err),
            "ordinary_top_sd_pp": uniform_top.std(),
            "conditional_top_sd_pp": rare_top.std(),
            "top_present_pct": 100 * (rare_top == y.max()).mean(),
            "order_sd_pp": err.std(),
            "joint_sd_pp": joint.std(),
            "mse_gap": diff,
            "variance_gap": var_gap,
            "squared_bias_gap": bias_gap,
            "variance_share_pct": 100 * var_gap / diff,
            "keep_all_rmse_pp": old.cell(r, "keep_all", 36)["rmse_pp"],
        }
        tables["diagnosis"].append(row)
        e = d["obs"]["order48"][:, 0] - d["truth"]
        # Keep the original natural frequencies even when rare rows have their own draws.
        effects = {
            "scenario": name,
            "scheme": scheme,
            "trials": len(e),
            "natural_bias_pp": e.mean(),
            "selective_bias_pp": old.cell(d, "selective48", "all")["bias_pp"],
            "means_only_bias_pp": old.cell(d, "means_only", "all")["bias_pp"],
            "keep_all_bias_pp": old.cell(d, "keep_all", "all")["bias_pp"],
        }
        # Expected contributions to the unguarded, ascending order48 linear rule.
        # Each column is centered at the all-board target, not its own mean.
        grouped = np.asarray(rule.prior.weights(scheme, 36)).reshape(3, 36)
        total = 0.0
        for field, values, w in zip(
            ("mean", "minimum", "maximum"), old.fit.scores(p).T, grouped, strict=True
        ):
            centered = old.fit.align.expected_ranks(values, 36, range(36)) + values.mean() - p.mean()
            contribution = float(centered @ w)
            effects[field + "_term_pp"] = contribution
            total += contribution
        effects["expected_linear_bias_pp"] = total
        effects["remaining_pp"] = e.mean() - total
        for k in old.base.SIZES:
            take = d["ns"] == k
            effects[f"stop{k}"] = take.sum()
            effects[f"part{k}_pp"] = e[take].sum() / len(e)
        incident = p[:, rule.INCIDENT].mean((0, 2)) - p.mean()
        for j, v in enumerate(incident, 1):
            effects[f"record{j}_pp"] = v
        tables["effects"].append(effects)
    if ref:
        raise ValueError("Incomplete archive verification.")


def centered_proxy(p, a):
    # Fixed median rule with a known expectation for uniform ordinary samples.
    # Given any positive band count, the selected members are a uniform subset
    # of that band. A zero count is assigned its exact mean for this diagnostic.
    y = p.mean(1)
    m = np.median(p, axis=1)
    x = m - p.min()
    band = (x > rule.LOW) & (x < rule.HIGH)
    ids = a[:, :36]
    n = band[ids].sum(1)
    centered = ((x - x[band].mean()) * band)[ids].sum(1) / np.maximum(n, 1)
    delta = y - m
    return rule.ratios("late")[1] * centered + (delta[ids].mean(1) - delta.mean())


def zoom(frame):
    p = old.prev.previous.compress(frame)
    store = []
    for seed in range(38007001, 38007021):
        a, b = old.old.draw_block(p, seed)
        d = evaluate(p, a, b, 0.2, "late")
        err = np.column_stack([d["obs"][m][:, 0] - d["truth"] for m in METHODS])
        uniform = p.mean(1)[a[:, :36]].mean(1) - d["truth"]
        proxy = centered_proxy(p, a)
        store.append((err, np.column_stack([uniform, proxy, uniform, uniform]), d["ns"], d["median"]))
    errors, control, stops, robust = (np.concatenate(rows) for rows in zip(*store, strict=True))
    rows = []
    for j, m in enumerate(METHODS):
        e = errors[:, j]
        corrected = e - control[:, j]
        mcse = corrected.std(ddof=1) / np.sqrt(len(e))
        rows.append(
            {
                "scenario": old.NAMES[2],
                "scheme": "late",
                "method": m,
                "trials": len(e),
                "stop24": (stops == 24).sum(),
                "stop36": (stops == 36).sum(),
                "median_used": robust.sum() if m == "band48" else 0,
                "bias_pp": e.mean(),
                "abs_bias_pp": abs(e.mean()),
                "rmse_pp": np.sqrt((e**2).mean()),
                "raw_se_pp": e.std(ddof=1) / np.sqrt(len(e)),
                "controlled_bias_pp": corrected.mean(),
                "controlled_se_pp": mcse,
                "controlled_lo_pp": corrected.mean() - 1.96 * mcse,
                "controlled_hi_pp": corrected.mean() + 1.96 * mcse,
            }
        )
    # For a comparison of absolute biases, use paired sums and differences.
    # The variance-reduction proxies must never enter an RMSE comparison.
    from statistics import NormalDist

    paired = []
    for label, values in (("raw", errors), ("controlled", errors - control)):
        a, b = (values[:, METHODS.index(m)] for m in ("selective48", "band48"))
        stats = {"method": label, "trials": len(a)}
        for name, v in (("difference", a - b), ("sum", a + b)):
            width = NormalDist().inv_cdf(1 - 0.05 / 8) * v.std(ddof=1) / np.sqrt(len(v))
            stats[name + "_pp"] = v.mean()
            stats[name + "_low_pp"] = v.mean() - width
            stats[name + "_high_pp"] = v.mean() + width
        paired.append(stats)
    return rows, paired
