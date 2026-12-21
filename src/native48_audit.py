"""Reproduce archived regressions and isolate source-ratio drift from all other effects."""

import numpy as np

import native48 as rule
import native48_batch as batch
import native48_windows as windows
from order48_study import cell, old, prev, summaries

SIX = (("drop_13", 24), ("drop_14", 24), ("drop_19", 24), ("drop_13", 36), ("drop_15", 36), ("drop_19", 36))


def check(actual, saved):
    for key in ("hits", "trials", "width_pp", "bias_pp", "rmse_pp"):
        if abs(actual[key] - float(saved[key])) > 1e-10:
            raise ValueError(f"Archive mismatch in {key}.")


def diagnose(tables, frames, shared):
    bad = {
        (r["scenario"], int(r["stop"]))
        for r in rule.prior.read("changes")
        if r["phase"] == "completed" and r["stop"] != "all" and int(r["bias_worse"])
    }
    if bad != set(SIX):
        raise ValueError("Regression list changed.")
    saved = {
        (r["scenario"], int(r["stop"]), r["method"]): r
        for r in rule.prior.read("overlap")
        if r["stop"] != "all" and int(r["supported"])
    }
    conditional = shared(frames[:20])
    for name, k in SIX:
        i = windows.LABELS.index(name)
        scheme = windows.scheme(i)
        p = prev.previous.compress(frames[i])
        if k == 36:
            a, b, _ = conditional[name]
        else:
            a, b = old.draw_block(p, 39007001)
        d = batch.evaluate(p, a, b, 0.2, scheme, sim=True, stop=36 if k == 36 else None)
        obs = {m: cell(d, m, k) for m in (*batch.METHODS, "order48")}
        for m in ("band48", "order48"):
            check(obs[m], saved[name, k, m])
        # Evaluation-board ratios enter only this accounting identity after scoring.
        x = p.mean(1) - p.min()
        members = (x > rule.prior.LOW) & (x < rule.prior.HIGH)
        base = x[members].mean()
        ratio = rule.prior.ratios(scheme)[0]
        drift = base * ratio - x.mean()
        ix = d["ns"] == k
        e = np.column_stack([d["obs"][m][ix, 0] - d["truth"] for m in ("order48", "band48")])
        matched = prev.paired(e, len(SIX))

        # Negative sign means an increase in absolute bias under band48.
        def sign(label, matched=matched):
            return int(matched[label + "_lo"] > 0) - int(matched[label + "_hi"] < 0)

        tables["diagnosis"].append(
            {
                "scenario": name,
                "scheme": scheme,
                "stop": k,
                "trials": len(e),
                "band_n": members.sum(),
                "near_edges": (np.minimum(abs(x - rule.prior.LOW), abs(x - rule.prior.HIGH)) <= 0.01).sum(),
                "source_ratio": ratio,
                "diagnostic_ratio": x.mean() / base,
                "ratio_error_pp": drift,
                "remainder_pp": e[:, 1].mean() - drift,
                "order_bias_pp": e[:, 0].mean(),
                "band_bias_pp": e[:, 1].mean(),
                "new_bias_pp": obs["native48"]["bias_pp"],
                "order_rmse_pp": obs["order48"]["rmse_pp"],
                "band_rmse_pp": obs["band48"]["rmse_pp"],
                "new_rmse_pp": obs["native48"]["rmse_pp"],
                "supported_increase": int(sign("diff") * sign("sum") == -1),
            }
        )


def replay(tables, frames, draw):
    # The compressed rule can change only enabled 345-board band_mean cases.
    # Other archived scenarios have 154 boards or fail the original central-span test.
    narrow = frames[0].mean(1)
    if np.ptp(narrow) * 0.15 / narrow.std() >= rule.prior.prior.prior.SPREAD:
        raise ArithmeticError("Need a full replay of SD 0.15.")
    records = [
        r
        for r in rule.prior.read("cells")
        if r["method"] == "band48"
        and int(r["supported"])
        and r["scenario"] not in windows.LABELS[2:4]
        and r["stop"] != "all"
    ]
    combined = []
    for phase, seed in (("check", 36007001), ("confirm", 37007001)):
        results = {}
        for i in (0, 1):
            name = windows.LABELS[i]
            p = prev.previous.compress(frames[i])
            a, b = old.draw_block(p, seed)
            u, v, _ = draw(p, seed + 999 + 1000 * i)
            for k, ids, cols in ((24, a, b), (36, u, v)):
                results[name, k] = batch.evaluate(
                    p, ids, cols, 0.2, windows.scheme(i), sim=True, stop=k if k == 36 else None
                )
        for r in records:
            if r["phase"] != phase:
                continue
            k = int(r["stop"])
            key = r["scenario"], k
            for m in batch.METHODS:
                if key in results and float(r["target"]) == 0.2:
                    check(cell(results[key], "band48", k), r)
                    row = cell(results[key], m, k)
                else:
                    row = {
                        k: float(r[k])
                        for k in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct", "hits", "trials")
                    }
                combined.append(dict(row, phase=phase, method=m, supported=1, kind=r["kind"], stop=k))
    tables["archive"] = list(summaries(combined, ("check", "confirm"), methods=batch.METHODS))
    if any(r["cells"] != 55 for r in tables["archive"] if r["group"] == "stops"):
        raise ValueError("Missing archived stops.")


def compare_six(tables):
    """Link the prior selection to paired new assignments on exactly those stops."""
    for name, k in SIX:
        for view, phase in (("compressed", "compressed"), ("raw", "raw")):
            rows = {
                r["method"]: r
                for r in tables[view]
                if r["scenario"] == name and r["target"] == 0.2 and r["stop"] == k and r["primary"]
            }
            a, b = (rows[m] for m in batch.METHODS)
            (matched,) = [
                r
                for r in tables["paired"]
                if r["phase"] == phase and r["scenario"] == name and r["target"] == 0.2 and r["stop"] == k
            ]
            yield {
                "phase": phase,
                "scenario": name,
                "stop": k,
                "trials": a["trials"],
                "band_abs_pp": a["abs_bias_pp"],
                "new_abs_pp": b["abs_bias_pp"],
                "band_rmse_pp": a["rmse_pp"],
                "new_rmse_pp": b["rmse_pp"],
                "coverage_pct": b["coverage_pct"],
                "supported_gain": matched["supported_gain"],
            }
