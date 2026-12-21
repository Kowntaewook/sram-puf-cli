"""Matched assignment replay with one fixed training window per evaluation."""

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import numpy as np

import align48_study as old
import order48 as rule
import order48_fit as fit
from align48_study import base, prev

MAIN = ("selective48", "single", "joint", "order48")
ABLATE = ("means_only", "keep_all")
STAGES = {"replay": 31007001, "check": 32007001, "confirm": 33007001, "shifted": 34007001}
NAMES = (*old.RARE, "records_01_09", "records_12_20")


def source(name):
    return "late" if name in (NAMES[0], NAMES[2], "auth_0.15") else "early"


def live(pairs, a, b, z, t, k, scheme, expected, active):
    n = base.PREFIX[t]
    data = {
        "prefix": [
            {"pairs_pct": pairs[j].tolist(), "triple": [v + 1 for v in base.boot.TRIPLES[c]], "mismatches": 0}
            for j, c in zip(a[:n], b[:n], strict=True)
        ],
        "continuation_pct": z[n:k].tolist(),
    }
    r = rule.calculate(data, len(pairs), t, k, scheme=scheme)
    np.testing.assert_allclose(
        [r[q] for q in ("verification_pct", "lower_pct", "upper_pct")], expected, rtol=0, atol=1e-10
    )
    if (r["adjusted"], r["union_boards"], r["records"]) != (active, max(k, n), 9 * n + 3 * max(0, k - n)):
        raise ValueError("Live route or invoice mismatch.")


def ordered(board, ids, y, z, scheme, old_point, active):
    """Remove selected slots from the point only. All rank descriptors use paid scores."""
    out = {m: old_point.copy() for m in ("order48", *ABLATE)}
    clipped = np.zeros(len(y), bool)
    omit = np.zeros_like(y, dtype=bool)
    if z.shape[1] == 36:
        for j in np.flatnonzero(active):
            omit[j, prev.rule.influential(z[j].tolist())] = True
    count = omit.sum(1)
    for j in (0, 1, 2):
        ix = np.flatnonzero(active & (count == j))
        if not len(ix):
            continue
        a = np.sort(y[ix], axis=1)
        ascending = a[:, 1] - a[:, 0] < a[:, -1] - a[:, -2]
        sub = ids[ix][~omit[ix]].reshape(len(ix), 36 - j)
        for trimmed, variants in ((sub, ("order48", "means_only")), (ids[ix], ("keep_all",))):
            size = trimmed.shape[1]
            x = fit.descriptors(board, trimmed)
            reflected = x[~ascending].reshape(-1, 3, size)
            x[~ascending] = reflected[:, [0, 2, 1], ::-1].reshape(-1, 3 * size)
            for m in variants:
                w = rule.weights(scheme, size, "means_only" if m == "means_only" else "order48")
                candidate = x[:, : len(w)] @ np.array(w)
                out[m][ix, 0] = np.clip(candidate, old_point[ix, 1], old_point[ix, 2])
                if m == "order48":
                    clipped[ix] = out[m][ix, 0] != candidate
    return out, clipped, count


def measure(pairs, ids, cols, t, scheme, conditional=False):
    board = fit.scores(pairs)
    f = board[:, 0]
    z = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)[ids, cols]
    ns = base.prev.stops(z, t)
    if conditional and (len(ids) != 3000 or not np.all(ns == 36)):
        raise ValueError("Wrong conditional assignments.")
    n = base.PREFIX[t]
    active = np.zeros(len(ns), bool)
    trim = active.copy()
    counts = np.zeros(len(ns), int)
    obs = {m: np.empty((len(ns), 3)) for m in (*MAIN, *ABLATE)}
    for k in base.SIZES:
        ix = np.flatnonzero(ns == k)
        if not len(ix):
            continue
        panels = ids[ix, :n]
        y = f[panels]
        triples = z[ix, :k]
        bank, use, _, _ = old.predict(y, triples, len(pairs), t, k, True)
        raw = bank["selective48"]
        new, clip, count = ordered(board, panels, y, triples, scheme, raw, use)
        for m, v in {"selective48": raw, "joint": bank["align48"], "single": bank[scheme], **new}.items():
            if not np.array_equal(v[:, 1:], raw[:, 1:]) or not np.isfinite(v).all():
                raise ArithmeticError("Invalid prediction or changed interval.")
            obs[m][ix] = v
        active[ix] = use
        trim[ix] = clip
        counts[ix] = count
        for j in np.unique(np.column_stack([use, clip, count]), axis=0, return_index=True)[1]:
            q = ix[j]
            live(pairs, ids[q], cols[q], z[q], t, k, scheme, obs["order48"][q], use[j])
    return {"obs": obs, "ns": ns, "used": active, "clipped": trim, "counts": counts, "truth": f.mean()}


def cell(d, m, k, **tags):
    ix = np.ones(len(d["ns"]), bool) if k == "all" else d["ns"] == k
    return prev.metrics(d["obs"][m][ix], d["truth"], k, method=m, **tags)


def explain(pairs, a, b, scheme):
    """Additive accounting for the earlier correction before and after clipping."""
    z = pairs[:, base.boot.TRIPLE_PAIRS].mean(2)[a, b][:, :36]
    f = pairs.mean(1)
    y = f[a[:, :36]]
    raw, route, _, _ = prev.predictions(y, z, len(pairs), 0.2, 36)
    use, X = fit.align.design(y, z, route, 36)
    row = next(r for r in old.rule.read("coefficients") if r["scheme"] == scheme and r["stop"] == "36")
    w = np.array([float(row[c]) for c in old.rule.COLUMNS])
    terms = X * w * use[:, None]
    original = raw["selective48"]
    point, clipped = fit.align.apply(original, y, (use, X), w)
    avg = y.mean(1)
    fallback = (~use) * (original[:, 0] - avg)
    delta = point[:, 0] - avg - terms.sum(1) - fallback
    err = point[:, 0] - f.mean()
    signed = err.mean()
    mse = (err**2).mean()
    if not np.isclose(
        (avg - f.mean()).mean() + terms.mean(0).sum() + fallback.mean() + delta.mean(),
        signed,
        atol=1e-12,
        rtol=0,
    ):
        raise AssertionError("Bias components do not add up.")
    return {
        "mean_pp": (avg - f.mean()).mean(),
        **{k + "_pp": v for k, v in zip(old.rule.COLUMNS, terms.mean(0), strict=True)},
        "fallback_pp": fallback.mean(),
        "clipping_pp": delta.mean(),
        "bias_pp": signed,
        "rmse_pp": np.sqrt(mse),
        "bias_share_pct": 100 * signed**2 / mse,
        "clipped": clipped.sum(),
        "active": use.sum(),
    }


def combine(chunks):
    return {
        "obs": {m: np.vstack([d["obs"][m] for d in chunks]) for m in (*MAIN, *ABLATE)},
        **{f: np.concatenate([d[f] for d in chunks]) for f in ("ns", "used", "clipped", "counts")},
        "truth": chunks[0]["truth"],
    }


def precision(tables, phase, name, d, r):
    tags = {"phase": phase, "scenario": name, "scheme": source(name)}
    for sample, k in ((d, "all"), (d, 24), (r, 36)):
        ix = sample["ns"] == k if k != "all" else np.ones(len(sample["ns"]), bool)
        e = np.column_stack([sample["obs"][m][ix, 0] - sample["truth"] for m in ("single", "order48")])
        tables["paired"].append(dict(**tags, stop=k, **prev.paired(e, 12)))
        for m in MAIN:
            tables["precision"].append(cell(sample, m, k, **tags))
        for m in ("order48", *ABLATE):
            tables["ablation"].append(
                dict(
                    **cell(sample, m, k, **tags),
                    active=sample["used"][ix].sum(),
                    omitted_one=(sample["counts"][ix] == 1).sum() if m != "keep_all" else 0,
                    omitted_two=(sample["counts"][ix] == 2).sum() if m != "keep_all" else 0,
                )
            )


def summaries(rows, phases=STAGES, *, methods=MAIN, output_phase=None):
    for phase in phases:
        for m in methods:
            valid = [r for r in rows if r["phase"] == phase and r["method"] == m and r["supported"]]
            stops = [r for r in valid if r["stop"] != "all"]
            groups = {
                "natural": [r for r in valid if r["stop"] == "all"],
                "stops": stops,
                "rare": [r for r in stops if r["kind"] == "conditional"],
            }
            groups.update({str(k): [r for r in stops if r["stop"] == k] for k in base.SIZES})
            for group, g in groups.items():
                if not g:
                    continue
                family = len(g) if group == "natural" else len(stops)
                yield dict(
                    phase=output_phase or phase,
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


def verify(tables):
    # Match all archived opposite-window cells and the historical full scenario costs.
    ref = {
        (r["scenario"], r["stop"], r["method"]): r
        for r in old.rule.read("holdout")
        if r["phase"] == "confirm"
    }
    for r in tables["cells"]:
        if (
            r["phase"] != "replay"
            or r["scenario"] not in old.RARE
            or r["target"] != 0.2
            or r["method"] == "order48"
            or not r["supported"]
        ):
            continue
        m = {"single": r["scheme"], "joint": "align48", "selective48": "selective48"}[r["method"]]
        before = ref.pop((r["scenario"], str(r["stop"]), m))
        for k in ("trials", "hits", "bias_pp", "rmse_pp", "width_pp"):
            if abs(r[k] - float(before[k])) > 1e-10:
                raise ValueError("Archived estimates changed.")
    if ref:
        raise ValueError("Partial comparison.")
    costs = {(r["scenario"], float(r["target"])): r for r in old.rule.read("cost") if r["phase"] == "confirm"}
    for r in tables["cost"]:
        if r["phase"] != "replay":
            continue
        f = costs.pop((r["scenario"], r["target"]))
        if any(abs(float(f[k]) - r[k]) > 1e-10 for k in ("peak", "boards", "records")):
            raise ValueError("Invoice changed.")
    if costs:
        raise ValueError("Missing cost comparison.")


def supplement(tables, m3, frames):
    """Check rare spike stops on independent assignments without changing ordinary frequencies."""
    needed = {
        (r["scenario"], r["target"], r["stop"])
        for r in tables["cells"]
        if r["phase"] == "confirm"
        and r["method"] == "order48"
        and not r["supported"]
        and r["scenario"] in ("plus10_one", "plus8_one")
    }
    if len(needed) != 5:
        raise ValueError("Unexpected sparse spike cells.")
    for name, p in prev.previous.cases(m3[0], frames[:2]):
        if name not in ("plus10_one", "plus8_one"):
            continue
        x = p[:, base.boot.TRIPLE_PAIRS].mean(2)
        a, b, z = base.draw(x, 35007001, 40000)
        for case, t, k in sorted(needed):
            if case != name:
                continue
            ix = np.flatnonzero(base.prev.stops(z, t) == k)[:3000]
            d = measure(p, a[ix], b[ix], t, source(name))
            if len(ix) != 3000 or not np.all(d["ns"] == k):
                raise ValueError("Incomplete supplement.")
            for m in MAIN:
                tables["supplement"].append(
                    cell(
                        d,
                        m,
                        k,
                        phase="completed",
                        scenario=name,
                        scheme=source(name),
                        target=t,
                        kind="supplement",
                    )
                )
    copied = [
        dict(r, phase="completed") for r in tables["cells"] if r["phase"] == "confirm" and r["supported"]
    ]
    tables["summary"].extend(summaries(copied + tables["supplement"], ("completed",)))


def run(m3, frames, draw=prev.previous.rare):
    base.verify_model()
    tables = defaultdict(list)
    old.inherit(tables, m3)
    for view in ("m3", "bills"):
        for r in tables[view]:
            if r["method"] == "align48":
                r["method"] = "order48"
    pool = defaultdict(list)
    for phase, seed in STAGES.items():
        shifted = phase == "shifted"
        cases = (
            zip(NAMES[2:], map(prev.previous.compress, frames[2:]), strict=True)
            if shifted
            else prev.previous.cases(m3[0], frames[:2])
        )
        for name, p in cases:
            scheme = source(name)
            a, b = old.draw_block(p, seed)
            for t in [0.2] if shifted else base.TARGETS:
                tag = {"phase": phase, "scenario": name, "scheme": scheme, "target": t, "kind": "ordinary"}
                d = measure(p, a, b, t, scheme)
                for k in old.stops(d):
                    tables["cells"].extend(cell(d, m, k, **tag) for m in MAIN)
                tables["cost"].append(old.invoice(d, t, phase, name))
                if t == 0.2:
                    ordinary = d
            if name not in NAMES:
                continue
            i = NAMES.index(name) % 2
            u, v, q = draw(p, seed + 999 + 1000 * i)
            tag = {"phase": phase, "scenario": name, "scheme": scheme, "target": 0.2, "kind": "conditional"}
            rare = measure(p, u, v, 0.2, scheme, True)
            tables["cells"].extend(cell(rare, m, 36, **tag) for m in MAIN)
            if phase == "replay":
                for fit_name in rule.SCHEMES:
                    tables["diagnosis"].append(
                        dict(
                            phase=phase,
                            scenario=name,
                            scheme=fit_name,
                            proposals=q,
                            **explain(p, u, v, fit_name),
                        )
                    )
            elif shifted:
                precision(tables, phase, name, ordinary, rare)
            else:
                pool[name].append((ordinary, rare))
                for label, (sign, shift) in prev.TRANSFORMS.items():
                    moved = sign * p + shift
                    if moved.min() < 0 or moved.max() > 100:
                        raise ValueError("Invalid shift.")
                    result = measure(moved, u, v, 0.2, scheme, True)
                    for m in MAIN:
                        tables["transfer"].append(cell(result, m, 36, transform=label, **tag))
    for name, rows in pool.items():
        precision(tables, "pooled", name, *(combine(chunks) for chunks in zip(*rows, strict=True)))
    verify(tables)
    tables["summary"] = list(summaries(tables["cells"]))
    supplement(tables, m3, frames)
    for table, rows in tables.items():
        if not rows or any(isinstance(v, float) and not np.isfinite(v) for r in rows for v in r.values()):
            raise ValueError("Non-finite table.")
        prev.write(table, rows, folder=rule.OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m3", type=Path, required=True)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    run(prev.study.rates(args.m3), fit.panels(args.auth))
