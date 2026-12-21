"""Matched evaluation of the frozen band estimator under the 48-board limit."""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

import band48 as rule
import band48_checks as checks
import band48_windows as windows
from band48_batch import METHODS, VARIANTS, base, evaluate, old, prev
from band48_rare import conditional

PHASES = {"check": 36007001, "confirm": 37007001}


def collect(rows, d, tags, k):
    for method in METHODS:
        rows.append(old.cell(d, method, k, **tags))


def samples(d, r):
    yield d, "all"
    yield d, 24
    if r is not None:
        yield r, 36


def pool(items):
    if not all(d["truth"] == items[0]["truth"] for d in items):
        raise ValueError("Different references.")
    return {
        "truth": items[0]["truth"],
        "obs": {m: np.vstack([d["obs"][m] for d in items]) for m in (*METHODS, *VARIANTS)},
        **{k: np.concatenate([d[k] for d in items]) for k in ("ns", "band", "median", "boundary")},
    }


def precision(tables, name, items):
    d, r = (pool(parts) for parts in zip(*items, strict=True))
    tags = {"phase": "pooled", "scenario": name, "scheme": old.source(name)}
    for group, k in samples(d, r):
        ix = group["ns"] == k if k != "all" else np.ones(len(group["ns"]), bool)
        collect(tables["precision"], group, tags, k)
        errors = np.column_stack([group["obs"][m][ix, 0] - group["truth"] for m in METHODS[:2]])
        tables["pairs"].append(dict(**tags, stop=k, **prev.paired(errors, 12)))
        for method in ("joint", "selective48"):
            other = np.column_stack([group["obs"][method][ix, 0] - group["truth"], errors[:, 1]])
            tables["references"].append(dict(**tags, method=method, stop=k, **prev.paired(other, 24)))
        for m in ("band48", *VARIANTS):
            tables["ablation"].append(old.cell(group, m, k, **tags))
        tables["support"].append(
            dict(
                **tags,
                stop=k,
                trials=ix.sum(),
                applied=group["band"][ix].sum(),
                median_used=group["median"][ix].sum(),
                clipped=group["boundary"][ix].sum(),
            )
        )


def main_panel(tables, m3, frames, draw):
    old.old.inherit(tables, m3)
    for name in ("m3", "bills"):
        for row in tables[name]:
            if row["method"] == "align48":
                row["method"] = "band48"
    pooled = defaultdict(list)
    for phase, seed in PHASES.items():
        cases = dict(prev.previous.cases(m3[0], frames[:2]))
        cases.update(zip(old.NAMES[2:], map(prev.previous.compress, frames[2:4]), strict=True))
        for name, p in cases.items():
            scheme = old.source(name)
            a, b = old.old.draw_block(p, seed)
            for t in [0.2] if name in old.NAMES[2:] else base.TARGETS:
                tags = {"phase": phase, "scenario": name, "scheme": scheme, "target": t, "kind": "ordinary"}
                d = evaluate(p, a, b, t, scheme)
                for k in old.old.stops(d):
                    collect(tables["cells"], d, tags, k)
                tables["cost"].append(old.old.invoice(d, t, phase, name))
                if t == 0.2:
                    ordinary = d
            if name not in old.NAMES:
                continue
            u, v, _tried = draw(p, seed + 999 + 1000 * old.NAMES.index(name))
            if len(u) != 3000:
                raise ValueError("Incomplete primary conditional sample.")
            rare = evaluate(p, u, v, 0.2, scheme, True)
            tags = {"phase": phase, "scenario": name, "scheme": scheme, "target": 0.2, "kind": "conditional"}
            collect(tables["cells"], rare, tags, 36)
            pooled[name].append((ordinary, rare))
            for label, (sign, shift) in prev.TRANSFORMS.items():
                moved = sign * p + shift
                if moved.min() < 0 or moved.max() > 100:
                    raise ValueError("Invalid transformed score.")
                z = evaluate(moved, u, v, 0.2, scheme, True)
                collect(tables["transfer"], z, dict(**tags, transform=label), 36)
        supplement(tables, cases, phase, seed)
    for name, items in pooled.items():
        precision(tables, name, items)


def supplement(tables, cases, phase, seed):
    need = {
        (r["scenario"], r["target"], r["stop"])
        for r in tables["cells"]
        if r["phase"] == phase
        and r["method"] == "band48"
        and not r["supported"]
        and r["scenario"] in ("plus10_one", "plus8_one")
    }
    for name, t, k in sorted(need):
        p = cases[name]
        a, b, z = base.draw(p[:, base.boot.TRIPLE_PAIRS].mean(2), seed + 5000, 40000)
        ix = np.flatnonzero(base.prev.stops(z, t) == k)[:3000]
        if len(ix) != 3000:
            raise ValueError("Not enough supplemental draws.")
        d = evaluate(p, a[ix], b[ix], t, old.source(name))
        tags = {
            "phase": phase,
            "scenario": name,
            "scheme": old.source(name),
            "target": t,
            "kind": "supplement",
        }
        collect(tables["cells"], d, tags, k)


def sensitivity(tables, frames, shared):
    rare = shared(frames)
    for name, scheme, p in windows.extra_cases(frames):
        a, b = old.old.draw_block(p, 39007001)
        d = evaluate(p, a, b, 0.2, scheme)
        tables["cost"].append(old.old.invoice(d, 0.2, "overlap", name))
        u, v, n = rare[name]
        tags = {"phase": "overlap", "scenario": name, "scheme": scheme, "target": 0.2}
        for k in old.old.stops(d):
            collect(tables["overlap"], d, dict(**tags, kind="ordinary", proposals=len(a)), k)
        if len(u):
            r = evaluate(p, u, v, 0.2, scheme, True)
            collect(tables["overlap"], r, dict(**tags, kind="conditional", proposals=n), 36)


def rare_check(tables, frames, tilted, draw):
    (p,) = [x for name, _, x in windows.extra_cases(frames) if name == "drop_17"]
    regular = prev.previous.compress(frames[1])
    for label, seed, frame in (
        ("supplement", 40007001, p),
        ("replicate", 41007001, p),
        ("crosscheck", 42007001, regular),
        ("ordinary_rejection", 36009000, regular),
    ):
        check = frame is regular
        if label == "ordinary_rejection":
            a, b, tried = draw(frame, seed)
        else:
            a, b, tried = tilted(frame, seed, rate=0.1 if check else 1.7)
        if len(a) != 3000 or np.any(np.diff(np.sort(a, axis=1), axis=1) == 0):
            raise ValueError("Invalid supplemental sample.")
        tags = {
            "phase": label,
            "scenario": old.NAMES[1] if check else "drop_17",
            "scheme": "early",
            "target": 0.2,
            "kind": "conditional",
            "proposals": tried,
        }
        d = evaluate(frame, a, b, 0.2, "early", True)
        collect(tables["supplement"], d, tags, 36)


def complete(tables):
    # Preserve the one accepted assignment in overlap.csv and its original summary.
    rows = [r for r in tables["overlap"] if r["supported"]]
    rows.extend(r for r in tables["supplement"] if r["phase"] == "supplement")
    return [dict(r, phase="completed") for r in rows]


def changes(tables):
    for rows in (tables["precision"], complete(tables)):
        match = {(r["scenario"], r["stop"]): r for r in rows if r["method"] == "order48"}
        for r in rows:
            if r["method"] != "band48":
                continue
            prior = match.pop((r["scenario"], r["stop"]))
            diff = r["abs_bias_pp"] - prior["abs_bias_pp"]
            delta = r["rmse_pp"] - prior["rmse_pp"]
            yield {
                "phase": r["phase"],
                "scenario": r["scenario"],
                "stop": r["stop"],
                "bias_change_pp": diff,
                "rmse_change_pp": delta,
                "bias_worse": int(diff > 0),
                "both_better": int(diff < 0 and delta < 0),
            }
        if match:
            raise ValueError("Missing comparator.")


def summary(tables):
    # Use the prior equal-cell summary and family-wise bounds unchanged.
    for phase in PHASES:
        rows = [r for r in tables["cells"] if r["phase"] == phase]
        for group, subset in [
            (phase, [r for r in rows if r["scenario"] not in old.NAMES[2:]]),
            (phase + "_shifted", [r for r in rows if r["scenario"] in old.NAMES[2:]]),
        ]:
            yield from old.summaries(subset, (phase,), methods=METHODS, output_phase=group)
    yield from old.summaries(tables["overlap"], ("overlap",), methods=METHODS)
    yield from old.summaries(complete(tables), ("completed",), methods=METHODS)


def save(tables):
    for table, rows in tables.items():
        if not rows or any(isinstance(x, float) and not np.isfinite(x) for r in rows for x in r.values()):
            raise ValueError("Invalid " + table)
        prev.write(table, rows, folder=rule.OUT)


def run(m3, frames, draw=prev.previous.rare, shared=windows.shared_rare, tilted=conditional):
    base.verify_model()
    tables = defaultdict(list)
    checks.reproduce(tables, frames, draw)
    tables["zoom"], tables["contrast"] = checks.zoom(frames[2])
    main_panel(tables, m3, frames, draw)
    sensitivity(tables, frames, shared)
    rare_check(tables, frames, tilted, draw)
    tables["changes"] = list(changes(tables))
    tables["summary"] = list(summary(tables))
    save(tables)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--m3", type=Path, required=True)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    run(prev.study.rates(args.m3), windows.panels(args.auth))
