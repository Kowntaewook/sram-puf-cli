"""Matched replay of selection bias, conditional coverage and measurement cost."""

import argparse
from collections import defaultdict
from math import sqrt
from pathlib import Path
from statistics import fmean

import numpy as np

import drift48_batch as old
import drift48_follow as previous
import selective48 as rule
from drift48_follow import base, score, study, write
from residual48_study import lower
from taper48_pairs import paired

SEEDS = {"original": 25007001, "repeat": 26007001, "fresh": 27007001}
RARE = ("auth_0.50", "auth_0.50_later")
MAIN = ("balanced", "drift48", "selective48")
TRANSFORMS = {
    "minus3": (1, -3),
    "minus0.2": (1, -0.2),
    "plus0.2": (1, 0.2),
    "plus3": (1, 3),
    "mirror": (-1, 12),
}


def predictions(y, z, total, t, k):
    if y.shape[1] != base.PREFIX[t] or z.shape != (len(y), k):
        raise ValueError("Use only the reservation and the reached observations.")
    # 'auto' in drift48_study is the first switch. Rebuild the follow-up baseline.
    previous_bank = study.predict(y, z, total, t, k)
    balanced = previous_bank[0]["balanced"]
    p, l, r = balanced.T
    before, mean_route, fpc = old.select(y, total, (p, (l + r) / 2, (r - l) / 2))
    new = before.copy()
    mean = y.mean(1)
    half = np.maximum(rule.prior.FLOOR, rule.SCALE * fpc)
    narrow = mean_route & (np.ptp(y, axis=1) > rule.EPS)
    new[narrow, 1] = np.maximum(0.0, mean[narrow] - half[narrow])
    new[narrow, 2] = np.minimum(100.0, mean[narrow] + half[narrow])
    weighted = new.copy()
    counts = np.zeros(len(y), int)
    blend = np.zeros(len(y), bool)
    if (t, k) == (0.2, 36):
        eligible = mean_route | (y.std(1, ddof=1) / sqrt(36) < rule.HISTORY_SE - rule.EPS)
        for i in np.flatnonzero(eligible & (np.ptp(y, axis=1) > rule.EPS)):
            slots = rule.influential(z[i].tolist())
            if not slots:
                new[i] = [mean[i], max(0.0, mean[i] - half[i]), min(100.0, mean[i] + half[i])]
                weighted[i] = new[i]
                continue
            counts[i] = len(slots)
            v, c, h, w = rule.corrected(y[i].tolist(), slots, total, fpc[i], p[i])
            blend[i] = bool(w)
            new[i] = [v, max(0.0, c - h), min(100.0, c + h)]
            weighted[i] = [c, new[i, 1], new[i, 2]]
    if not np.isfinite(new).all() or np.any(new[:, 2] <= new[:, 1]):
        raise ArithmeticError("Invalid new estimate.")
    # Cross the endpoint midpoint and radius independently of the reported point.
    old_mid = before[:, 1:].mean(1)
    old_h = (before[:, 2] - before[:, 1]) / 2
    mid = new[:, 1:].mean(1)
    h = (new[:, 2] - new[:, 1]) / 2
    bank = {
        "balanced": balanced,
        "drift48": before,
        "selective48": new,
        "mean_t": previous_bank[0]["mean_t"],
        "reweighted": weighted,
        "center_only": np.column_stack([new[:, 0], mid - old_h, mid + old_h]),
        "width_only": np.column_stack([before[:, 0], old_mid - h, old_mid + h]),
    }
    return bank, mean_route, counts, blend


def check(pairs, ids, cols, z, t, k, expected):
    n = base.PREFIX[t]
    data = {
        "prefix": [
            {"pairs_pct": pairs[j].tolist(), "triple": [v + 1 for v in base.boot.TRIPLES[c]], "mismatches": 0}
            for j, c in zip(ids[:n], cols[:n], strict=True)
        ],
        "continuation_pct": z[n:k].tolist(),
    }
    r = rule.calculate(data, len(pairs), t, k)
    np.testing.assert_allclose(
        [r["verification_pct"], r["lower_pct"], r["upper_pct"]], expected, atol=1e-10, rtol=0
    )
    if (r["union_boards"], r["records"]) != (max(n, k), 9 * n + 3 * max(0, k - n)):
        raise ArithmeticError("Live invoice mismatch.")


def metrics(values, truth, stop, **tag):
    r = score(values, truth, 8 if stop == "all" else 24)
    r["low_pct"] = max(0.0, r["low_pct"])
    return dict(
        **tag, stop=stop, supported=int(len(values) >= 3000), **r, excess_pp=max(0.0, r["coverage_pct"] - 95)
    )


def diagnosis(y, z, truth, f, route, counts, blend, bank, tag):
    first = z[:, :24]
    last = y[:, 24:]
    high = y[:, :24].max(1) == f.max()
    rank = np.argmax(abs(first - first.mean(1, keepdims=True)), axis=1)
    peak = y[np.arange(len(y)), rank]
    full = y.mean(1) - truth
    before = bank["drift48"][:, 0] - truth
    anchor = bank["balanced"][:, 0] - truth
    sq = before.mean() ** 2 - anchor.mean() ** 2
    delta = np.mean(before**2 - anchor**2)
    return dict(
        **tag,
        trials=len(y),
        first24_bias_pp=y[:, :24].mean() - truth,
        last12_bias_pp=last.mean() - truth,
        first24_triple_bias_pp=first.mean() - truth,
        last12_triple_bias_pp=z[:, 24:].mean() - truth,
        top24_pct=100 * high.mean(),
        random24_pct=2400 / len(f),
        top_contribution_pp=(peak.mean() - truth) / 36,
        mean_bias_pp=full.mean(),
        gate_delta_pp=(before - full).mean(),
        mean_chosen=route.sum(),
        mse_delta=delta,
        squared_bias_delta=sq,
        variance_delta=delta - sq,
        squared_bias_share_pct=100 * sq / delta,
        one=(counts == 1).sum(),
        two=(counts == 2).sum(),
        blend=blend.sum(),
        anchor_mean_corr=np.corrcoef(anchor, full)[0, 1],
    )


def evaluate(pairs, ids, cols, phase, name, tables, proposals=None, transform=None):
    f = pairs.mean(1)
    ref = f.mean()
    x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
    z = x[ids, cols]
    conditional = proposals is not None
    if conditional and (len(ids) != 3000 or not np.all(base.prev.stops(z, 0.2) == 36)):
        raise ValueError("Incomplete or invalid rare assignments.")
    for t in (0.2,) if conditional else base.TARGETS:
        ns = base.prev.stops(z, t)
        tag = {
            "phase": phase,
            "scenario": name,
            "target": t,
            "kind": "conditional" if conditional else "ordinary",
        }
        pieces = defaultdict(list)
        for k in base.SIZES:
            sel = ns == k
            if not sel.any():
                continue
            y = f[ids[sel, : base.PREFIX[t]]]
            bank, route, counts, blend = predictions(y, z[sel, :k], len(f), t, k)
            _, index = np.unique(np.column_stack([route, counts, blend]), axis=0, return_index=True)
            for i in index:
                j = np.flatnonzero(sel)[i]
                check(pairs, ids[j], cols[j], z[j], t, k, bank["selective48"][i])
            if transform:
                for m in (*MAIN, "reweighted"):
                    tables["transfer"].append(metrics(bank[m], ref, k, **tag, transform=transform, method=m))
                continue
            if conditional:
                tables["diagnosis"].append(diagnosis(y, z[sel, :k], ref, f, route, counts, blend, bank, tag))
                for m in ("drift48", "balanced"):
                    errors = np.column_stack([bank[m][:, 0] - ref, bank["selective48"][:, 0] - ref])
                    tables["paired"].append(dict(**tag, method=m, **paired(errors, 12)))
            for m in bank if conditional else MAIN:
                tables["cells"].append(metrics(bank[m], ref, k, **tag, proposals=proposals, method=m))
                pieces[m].append(bank[m])
        if not conditional:
            for m, v in pieces.items():
                tables["cells"].append(metrics(np.vstack(v), ref, "all", **tag, proposals=None, method=m))
            n = base.PREFIX[t]
            used = np.maximum(ns, n)
            tables["cost"].append(
                dict(
                    **tag,
                    peak=used.max(),
                    boards=used.mean(),
                    records=(9 * n + 3 * (used - n)).mean(),
                    added_boards=0,
                    added_records=0,
                )
            )


def m3_replay(pairs, i, tables):
    f = pairs.mean(1)
    x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
    bounds = list(study.bounds(i, pairs))
    window = bounds[0]["window"]
    for phase, seeds in study.PHASES.items():
        obs = defaultdict(list)
        bills = defaultdict(list)
        for seed in seeds.values():
            for b in range(6):
                extra = b == 5
                key = base.block_seed(seed, i, b if not extra else 0, extra=extra)
                ids, cols, z = base.draw(x, key, base.BATCH * (2 if extra else 1))
                if np.any(base.prev.stops(z, 0.2) != 24):
                    raise ValueError("Impossible M3 stop.")
                if extra:
                    ids, cols, z = (a[: base.CONDITIONAL] for a in (ids, cols, z))
                for t in base.TARGETS:
                    if extra and (t, 24) not in base.RARE:
                        continue
                    n = base.PREFIX[t]
                    y = f[ids[:, :n]]
                    # Both old and new rules always use the mean. Refuse any other branch.
                    prior, route, fpc = old.select(y, len(f), (np.nan, np.nan, np.nan))
                    if (
                        not route.all()
                        or not np.isfinite(prior).all()
                        or (np.ptp(y, axis=1) <= rule.EPS).any()
                    ):
                        raise ArithmeticError("Unexpected M3 branch.")
                    point = prior[:, 0]
                    h = np.maximum(rule.prior.FLOOR, rule.SCALE * fpc)
                    new = np.column_stack((point, point - h, point + h))
                    if b in (0, 5):
                        check(pairs, ids[0], cols[0], z[0], t, 24, new[0])
                    for m, v in (("drift48", prior), ("selective48", new)):
                        obs[t, m, extra].append(v)
                    if not extra:
                        fixed, used = base.requests(cols, np.full(len(ids), 24), t, key)
                        for m, mask in (("fixed46", fixed), ("selective48", used)):
                            bills[t, m].append(base.invoice(mask, base.source.WINDOWS[i][0]))
        for t in base.TARGETS:
            tag = {"phase": phase, "window": window, "target": t}
            for k in ("all", 24):
                cond = (t, k) in base.RARE
                for m in ("drift48", "selective48"):
                    tables["m3"].append(
                        metrics(
                            np.vstack(obs[t, m, cond]),
                            f.mean(),
                            k,
                            **tag,
                            kind="conditional" if cond else "ordinary",
                            method=m,
                        )
                    )
            for m in ("fixed46", "selective48"):
                b = np.vstack(bills[t, m])
                tables["bills"].append(
                    dict(
                        **tag,
                        method=m,
                        peak=b[:, 0].max(),
                        boards=b[:, 0].mean(),
                        records=b[:, 1].mean(),
                        cycles=b[:, 2].mean(),
                    )
                )


def verify(tables):
    def verify_rows(old, new, fields, keys):
        def idx(r):
            return tuple(str(r[k]) for k in keys)

        refs = {idx(r): r for r in old}
        for r in new:
            ref = refs.pop(idx(r))
            np.testing.assert_allclose(
                [float(r[c]) for c in fields], [float(ref[c]) for c in fields], atol=1e-10, rtol=0.0
            )
        if refs:
            raise ValueError("Incomplete reference match.")

    perf = ("trials", "hits", "bias_pp", "rmse_pp", "width_pp")
    verify_rows(
        [r for r in rule.prior.read("follow") if r["method"] == "auto"],
        [r for r in tables["cells"] if r["phase"] == "original" and r["method"] == "drift48"],
        perf,
        ("scenario", "target", "stop", "kind"),
    )
    verify_rows(
        [r for r in rule.prior.read("cells") if r["method"] == "auto" and r["sample"] == "pooled"],
        [r for r in tables["m3"] if r["method"] == "drift48"],
        perf,
        ("phase", "window", "target", "stop"),
    )
    verify_rows(
        [
            {**r, "method": "selective48" if r["method"] == "auto" else "fixed46"}
            for r in rule.prior.read("cost")
            if r["sample"] == "pooled"
        ],
        tables["bills"],
        ("peak", "boards", "records", "cycles"),
        ("phase", "window", "target", "method"),
    )
    if max(r["peak"] for r in tables["cost"] + tables["bills"]) > 48:
        raise ValueError("Exceeded 48.")


def history():
    routes = rule.prior.read("routing")
    if sum(int(r["trials"]) for r in routes) != 31820000:
        raise ValueError("Missing historical routes.")
    boundary = min(float(r["min_se_pp"]) for r in routes if (r["target"], r["stop"]) == ("0.2", "36"))
    if abs(boundary - rule.HISTORY_SE) > rule.EPS:
        raise ValueError("Historical lower edge changed.")
    for r in routes:
        t = float(r["target"])
        n = base.PREFIX[t]
        se = float(r["min_se_pp"])
        if rule.prior.choose(se, float(r["min_core_pp"]), n) or (
            (t, int(r["stop"])) == (0.2, 36) and se < rule.HISTORY_SE - rule.EPS
        ):
            raise ValueError("Historical scores cannot be reused.")
    return rule.prior.read("history")


def summaries(rows, is_m3=False):
    for phase in dict.fromkeys(r["phase"] for r in rows):
        for m in MAIN[1:] if is_m3 else MAIN:
            current = [r for r in rows if r["phase"] == phase and r["method"] == m and r["supported"]]
            stops = [r for r in current if r["stop"] != "all"]
            groups = {"natural": [r for r in current if r["stop"] == "all"], "stops": stops}
            if not is_m3:
                groups.update(rare=[r for r in stops if r["kind"] == "conditional"])
                for k in base.SIZES:
                    groups[str(k)] = [r for r in stops if r["stop"] == k]
            for name, g in groups.items():
                if not g:
                    raise ValueError(f"Missing supported rows for {phase} {name}.")
                family = len(g) if name == "natural" else len(stops)
                yield dict(
                    phase=phase,
                    group=name,
                    method=m,
                    cells=len(g),
                    **{
                        k: fmean(r[k] for r in g)
                        for k in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct", "excess_pp")
                    },
                    minimum_pct=min(r["coverage_pct"] for r in g),
                    low_min_pct=min(r["low_pct"] for r in g),
                    simultaneous_min_pct=max(0.0, min(lower(r["hits"], r["trials"], family) for r in g)),
                    pass95=sum(r["coverage_pct"] >= 95 for r in g),
                )


def marginal(rows):
    """Reconstruct natural signed bias from actual frequencies, never rare draws."""
    for phase in SEEDS:
        for name in RARE:
            for method in MAIN:
                subset = {
                    r["stop"]: r
                    for r in rows
                    if r["phase"] == phase
                    and r["scenario"] == name
                    and r["method"] == method
                    and r["target"] == 0.2
                    and r["kind"] == "ordinary"
                }
                total = subset["all"]["trials"]
                part = {
                    k: subset[k]["trials"] * subset[k]["bias_pp"] / total if k in subset else 0.0
                    for k in base.SIZES
                }
                if abs(sum(part.values()) - subset["all"]["bias_pp"]) > 1e-12:
                    raise ValueError("Unmatched natural bias.")
                yield {
                    "phase": phase,
                    "scenario": name,
                    "method": method,
                    "trials": total,
                    "reached36": subset.get(36, {}).get("trials", 0),
                    "contribution24_pp": part[24],
                    "contribution36_pp": part[36],
                    "contribution48_pp": part[48],
                    "bias_pp": sum(part.values()),
                    "rmse_pp": subset["all"]["rmse_pp"],
                }


def run(matrices, auth, draw=previous.rare):
    base.verify_model()
    tables = defaultdict(list)
    tables["history"] = history()
    for i, pairs in enumerate(matrices):
        m3_replay(pairs, i, tables)
    for phase, seed in SEEDS.items():
        for name, pairs in previous.cases(matrices[0], auth):
            ids, cols, _ = base.draw(pairs[:, base.boot.TRIPLE_PAIRS].mean(2), seed, 20000)
            evaluate(pairs, ids, cols, phase, name, tables)
            if name in RARE:
                a, c, q = draw(pairs, seed + 999 + 1000 * RARE.index(name))
                evaluate(pairs, a, c, phase, name, tables, q)
                if phase != "original":
                    for label, (sign, shift) in TRANSFORMS.items():
                        moved = sign * pairs + shift
                        if moved.min() < 0 or moved.max() > 100:
                            raise ValueError("Invalid score transformation.")
                        evaluate(moved, a, c, phase, name, tables, q, label)
    verify(tables)
    tables["marginal"] = list(marginal(tables["cells"]))
    tables["summary"] = list(summaries(tables["cells"]))
    tables["m3_summary"] = list(summaries(tables["m3"], True))
    for name, rows in tables.items():
        if not rows or any(isinstance(v, float) and not np.isfinite(v) for r in rows for v in r.values()):
            raise ValueError(f"Invalid {name} table.")
        write(name, rows, folder=rule.OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m3", type=Path, required=True)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    run(study.rates(args.m3), base.prev.authentimem(args.auth)[1:])
