"""Replay frozen align48 on matched ordinary and rare assignments."""

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import numpy as np

import align48_fit as model
from align48_fit import prev, rule

PHASES = {"development": 27007001, "check": 30007001, "confirm": 31007001}
MAIN = ("drift48", "selective48", "align48")
RARE = prev.RARE
base = prev.base


def live(pairs, a, b, z, t, k, expected, used):
    n = base.PREFIX[t]
    data = {
        "prefix": [
            {"pairs_pct": pairs[j].tolist(), "triple": [v + 1 for v in base.boot.TRIPLES[c]], "mismatches": 0}
            for j, c in zip(a[:n], b[:n], strict=True)
        ],
        "continuation_pct": z[n:k].tolist(),
    }
    row = rule.calculate(data, len(pairs), t, k)
    np.testing.assert_allclose(
        [row[f] for f in ("verification_pct", "lower_pct", "upper_pct")], expected, rtol=0, atol=1e-10
    )
    if row["aligned"] != used or (row["union_boards"], row["records"]) != (
        max(n, k),
        9 * n + 3 * max(0, k - n),
    ):
        raise ValueError("Live route or cost mismatch.")


def predict(y, z, total, t, k, extra):
    bank, route, _, _ = prev.predictions(y, z, total, t, k)
    old = bank["selective48"]
    mask = clipped = np.zeros(len(y), bool)
    alternate = {}
    bank["align48"] = old
    if t == 0.2 and k in (24, 36):
        data = model.design(y, z, route, k)
        mask = data[0]
        bank["align48"], clipped = model.apply(old, y, data, np.array(rule.weights(k)))
        if extra:
            for r in rule.read("coefficients"):
                if int(r["stop"]) == k and r["scheme"] != "both":
                    w = np.array([float(r[c]) for c in rule.COLUMNS])
                    bank[r["scheme"]], alternate[r["scheme"]] = model.apply(old, y, data, w)
    elif extra:
        bank.update(early=old, late=old)
    if not np.array_equal(old[:, 1:], bank["align48"][:, 1:]):
        raise ArithmeticError("Interval changed.")
    return bank, mask, clipped, alternate


def measure(pairs, a, b, t, conditional=False, extra=False, check=False):
    f = pairs.mean(1)
    z = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)[a, b]
    ns = base.prev.stops(z, t)
    if conditional and (len(ns) != 3000 or not (ns == 36).all()):
        raise ValueError("Invalid conditional draws.")
    n = base.PREFIX[t]
    y = f[a[:, :n]]
    used = np.zeros(len(a), bool)
    clipped = np.zeros(len(a), bool)
    alternate = {m: np.zeros(len(a), bool) for m in ("early", "late")} if extra else {}
    obs = {}
    for k in base.SIZES:
        ix = np.flatnonzero(ns == k)
        if not len(ix):
            continue
        bank, active, trim, other = predict(y[ix], z[ix, :k], len(f), t, k, extra)
        if check:
            for i in np.unique(np.column_stack([active, trim]), axis=0, return_index=True)[1]:
                j = ix[i]
                live(pairs, a[j], b[j], z[j], t, k, bank["align48"][i], active[i])
        used[ix] = active
        clipped[ix] = trim
        for scheme, flags in other.items():
            alternate[scheme][ix] = flags
        for m in (
            *MAIN,
            *(("early", "late") if extra else ()),
            *(("balanced", "reweighted") if conditional else ()),
        ):
            if m not in obs:
                obs[m] = np.empty((len(ns), 3))
            obs[m][ix] = bank[m]
    # Diagnostic only. Center the ascending (ungated) linear statistic over
    # the entire frame after prediction. Never use this in a conditional cell.
    mu = y.mean(1)
    proxy = mu
    if t == 0.2 and not conditional:
        x = np.sort(y, axis=1)[:, rule.RANKS] - mu[:, None]
        proxy = mu + (x - model.expected_ranks(f)) @ np.array(rule.weights(24)[: len(rule.RANKS)])
    return {
        "obs": obs,
        "ns": ns,
        "used": used,
        "clipped": clipped,
        "mean": mu,
        "truth": f.mean(),
        "proxy": proxy,
        "alternate": alternate,
    }


def metrics(d, m, k, **tag):
    take = np.ones(len(d["ns"]), bool) if k == "all" else d["ns"] == k
    flags = d.get("alternate", {}).get(m, d["clipped"] if m == "align48" else None)
    return dict(
        **prev.metrics(d["obs"][m][take], d["truth"], k, method=m, **tag),
        active=int(d["used"][take].sum()) if flags is not None else 0,
        clipped=int(flags[take].sum()) if flags is not None else 0,
    )


def stops(d):
    return ["all", *[k for k in base.SIZES if (d["ns"] == k).any()]]


def contributions(d, phase, name, m):
    e = d["obs"][m][:, 0] - d["truth"]
    diff = d["obs"][m][:, 0] - d["mean"]
    control = d["obs"][m][:, 0] - (d["proxy"] if m == "align48" else d["mean"])
    ns = d["ns"]
    parts = {f"from{k}_pp": e[ns == k].sum() / len(e) for k in base.SIZES}
    assert abs(sum(parts.values()) - e.mean()) < 1e-12
    return dict(
        phase=phase,
        scenario=name,
        method=m,
        trials=len(e),
        n24=(ns == 24).sum(),
        n36=(ns == 36).sum(),
        n48=(ns == 48).sum(),
        **parts,
        bias_pp=e.mean(),
        mcse_pp=e.std(ddof=1) / np.sqrt(len(e)),
        relative_bias_pp=diff.mean(),
        control_bias_pp=control.mean(),
        control_mcse_pp=control.std(ddof=1) / np.sqrt(len(e)),
        relative_mcse_pp=diff.std(ddof=1) / np.sqrt(len(e)),
    )


def diagnostic(d, phase, name, label, original, sign, shift):
    reference = d["truth"]
    obs = d["obs"]

    def err(m):
        return obs[m][:, 0] - reference

    before = err("drift48")
    old = err("selective48")
    rw = err("reweighted")
    delta = old - rw
    variance = old.var() - before.var()
    sq = old.mean() ** 2 - before.mean() ** 2
    cov = 2 * ((rw - rw.mean()) * (delta - delta.mean())).mean()
    assert np.isclose(variance + sq, (old**2 - before**2).mean())
    assert np.isclose(delta.var() + cov, old.var() - rw.var())
    return dict(
        phase=phase,
        scenario=name,
        transform=label,
        trials=len(old),
        balanced_bias_pp=err("balanced").mean(),
        balanced_rmse_pp=np.sqrt((err("balanced") ** 2).mean()),
        drift_bias_pp=before.mean(),
        selective_bias_pp=old.mean(),
        reweighted_bias_pp=rw.mean(),
        reweighted_rmse_pp=np.sqrt((rw**2).mean()),
        adjustment_pp=delta.mean(),
        adjustment_var=delta.var(),
        twice_cov=cov,
        squared_bias_delta=sq,
        variance_delta=variance,
        mse_delta=variance + sq,
        **{
            m + "_max_shift_error_pp": np.max(abs(obs[m][:, 0] - (sign * original["obs"][m][:, 0] + shift)))
            for m in ("selective48", "align48")
        },
    )


def combine(chunks):
    fields = ("ns", "used", "clipped", "mean", "proxy")
    return dict(
        truth=chunks[0]["truth"],
        obs={m: np.vstack([d["obs"][m] for d in chunks]) for m in MAIN},
        **{f: np.concatenate([d[f] for d in chunks]) for f in fields},
    )


def precision(tables, phase, name, ordinary, rare):
    tables["natural"].extend(contributions(ordinary, phase, name, m) for m in MAIN)
    for d, k in [(ordinary, "all"), (ordinary, 24), (rare, 36)]:
        for m in MAIN:
            tables["precision"].append(metrics(d, m, k, phase=phase, scenario=name))
        if phase == "pooled":
            ix = d["ns"] == k if k != "all" else np.ones(len(d["ns"]), bool)
            e = np.column_stack([d["obs"][m][ix, 0] - d["truth"] for m in MAIN[1:]])
            tables["pairs"].append(dict(phase=phase, scenario=name, stop=k, **prev.paired(e, 6)))


def draw_block(pairs, seed):
    x = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)
    return base.draw(x, seed, 20000)[:2]


def precise(pairs, seed):
    return combine([measure(pairs, *draw_block(pairs, seed + i), 0.2) for i in range(10)])


def summarize(rows):
    for phase in PHASES:
        for m in MAIN:
            valid = [r for r in rows if r["phase"] == phase and r["method"] == m and r["supported"]]
            stops = [r for r in valid if r["stop"] != "all"]
            groups = {
                "natural": [r for r in valid if r["stop"] == "all"],
                "stops": stops,
                "rare": [r for r in stops if r["kind"] == "conditional"],
            }
            groups.update({str(k): [r for r in stops if r["stop"] == k] for k in base.SIZES})
            for group, g in groups.items():
                family = len(g) if group == "natural" else len(stops)
                yield dict(
                    phase=phase,
                    method=m,
                    group=group,
                    cells=len(g),
                    **{
                        f: fmean(r[f] for r in g)
                        for f in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct")
                    },
                    minimum_pct=min(r["coverage_pct"] for r in g),
                    simultaneous_min_pct=max(0, min(prev.lower(r["hits"], r["trials"], family) for r in g)),
                    pass95=sum(r["coverage_pct"] >= 95 for r in g),
                )


def invoice(d, t, phase, name):
    n = base.PREFIX[t]
    paid = np.maximum(n, d["ns"])
    if paid.max() > 48:
        raise ValueError("Board limit exceeded.")
    return {
        "phase": phase,
        "scenario": name,
        "target": t,
        "kind": "ordinary",
        "peak": paid.max(),
        "boards": paid.mean(),
        "records": (9 * n + 3 * (paid - n)).mean(),
        "added_boards": 0,
        "added_records": 0,
    }


def inherit(tables, m3):
    # The largest possible fourth-to-fourth spread is attained by including
    # both sets of four extremes, regardless of the sampling order.
    for i, p in enumerate(m3):
        list(prev.study.bounds(i, p))
        a = np.sort(p.mean(1))
        if a[-4] - a[3] >= rule.SPREAD - rule.EPS:
            raise ValueError("M3 needs a new replay.")
    tables["history"] = prev.history()
    for table in ("m3", "bills"):
        tables[table] = [
            dict(r, method="align48" if r["method"] == "selective48" else r["method"])
            for r in rule.prior.read(table)
        ]


def previous_match(tables):
    for table, keys, fields in [
        (
            "cells",
            ("scenario", "target", "kind", "method", "stop"),
            ("trials", "hits", "bias_pp", "rmse_pp", "width_pp"),
        ),
        (
            "transfer",
            ("scenario", "target", "kind", "method", "transform"),
            ("trials", "hits", "bias_pp", "rmse_pp", "width_pp"),
        ),
        ("cost", ("scenario", "target"), ("peak", "boards", "records")),
    ]:

        def key(r, keys=keys):
            return tuple(str(r[k]) for k in keys)

        refs = {
            key(r): r
            for r in rule.prior.read(table)
            if r["phase"] == "fresh" and r.get("method", "drift48") in MAIN[:2]
        }
        for r in tables[table]:
            if r["phase"] != "development" or r.get("method", "drift48") not in MAIN[:2]:
                continue
            old = refs.pop(key(r))
            np.testing.assert_allclose(
                [r[k] for k in fields], [float(old[k]) for k in fields], rtol=0, atol=1e-10
            )
        if refs:
            raise ValueError("Missing archived results.")


def holdout(d, tables, tag, conditional):
    other = "late" if tag["scenario"] == RARE[0] else "early"
    for k in [36] if conditional else ["all", 24]:
        for m in ("selective48", "align48", other):
            tables["holdout"].append(metrics(d, m, k, **tag))


def run(m3, auth, draw=prev.previous.rare):
    base.verify_model()
    tables = defaultdict(list)
    inherit(tables, m3)
    pool = defaultdict(list)
    for phase, seed in PHASES.items():
        for name, p in prev.previous.cases(m3[0], auth):
            a, b = draw_block(p, seed)
            for t in base.TARGETS:
                focus = t == 0.2 and name in RARE
                tag = {"phase": phase, "scenario": name, "target": t, "kind": "ordinary"}
                d = measure(p, a, b, t, extra=focus, check=True)
                for k in stops(d):
                    tables["cells"].extend(metrics(d, m, k, **tag) for m in MAIN)
                tables["cost"].append(invoice(d, t, phase, name))
                if focus:
                    holdout(d, tables, tag, False)
                    tables["natural"].extend(contributions(d, phase, name, m) for m in MAIN)
            if name not in RARE:
                continue
            i = RARE.index(name)
            u, v, _q = draw(p, seed + 999 + 1000 * i)
            tag = {"phase": phase, "scenario": name, "target": 0.2, "kind": "conditional"}
            rare = measure(p, u, v, 0.2, True, True, True)
            holdout(rare, tables, tag, True)
            tables["cells"].extend(metrics(rare, m, 36, **tag) for m in MAIN)
            tables["diagnosis"].append(diagnostic(rare, phase, name, "original", rare, 1, 0))
            for label, (sign, shift) in prev.TRANSFORMS.items():
                moved = sign * p + shift
                if moved.min() < 0 or moved.max() > 100:
                    raise ValueError("Invalid shift")
                d = measure(moved, u, v, 0.2, True, check=True)
                tables["diagnosis"].append(diagnostic(d, phase, name, label, rare, sign, shift))
                for m in MAIN:
                    tables["transfer"].append(metrics(d, m, 36, transform=label, **tag))
            if phase == "development":
                continue
            for factor in (0.9, 1.1):
                moved = p.mean() + factor * (p - p.mean())
                d = measure(moved, a, b, 0.2, check=True)
                for k in stops(d):
                    for m in MAIN:
                        tables["transfer"].append(
                            metrics(d, m, k, transform=f"scale{factor}", **{**tag, "kind": "ordinary"})
                        )
            big = precise(p, seed)
            precision(tables, phase + "_large", name, big, rare)
            pool[name].append((big, rare))
    for name, rows in pool.items():
        precision(tables, "pooled", name, *(combine(blocks) for blocks in zip(*rows, strict=True)))
    previous_match(tables)
    tables["summary"] = list(summarize(tables["cells"]))
    for table, rows in tables.items():
        if not rows or any(isinstance(v, float) and not np.isfinite(v) for r in rows for v in r.values()):
            raise ValueError("Bad results.")
        prev.write(table, rows, folder=rule.OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m3", type=Path, required=True)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    run(prev.study.rates(args.m3), base.prev.authentimem(args.auth)[1:])
