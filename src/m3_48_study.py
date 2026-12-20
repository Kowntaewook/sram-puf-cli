"""Independent replay. No model fitting and no access to archive identities at prediction time."""

import argparse
import csv
import hashlib
from collections import defaultdict
from itertools import combinations
from math import sqrt
from pathlib import Path
from statistics import fmean

import numpy as np

import boot
import m3_48_source as source
import range48_external as scalar
import range48_follow as frozen
from budget48_study import TRIPLE_MASK
from precision48_method import PREFIX, prefix
from residual48_study import lower
from strata48_replay import RARE, prev
from taper48_pairs import paired

OUT = source.ROOT / "results/m3_48"
SEEDS = {"fresh": 24005011, "confirm": 24005021}
METHODS = ("robust", "balanced", "range", "guard", "natural")
SIZES = (24, 36, 48)
TARGETS = tuple(sorted(PREFIX))
CONDITIONAL = 3000
PROPOSALS = 50
BATCH = 10000
MASK7 = np.array([sum(1 << j for j in group) for group in combinations(range(9), 7)], dtype=np.int16)
LAST = np.array([i.bit_length() for i in range(512)])
COUNT = np.array([i.bit_count() for i in range(512)])


def verify_model():
    lock = source.ROOT / "validation/m3_48_model.sha256"
    lines = lock.read_text().splitlines()
    if len(lines) != 38:
        raise ValueError("Incomplete model lock.")
    for line in lines:
        digest, path = line.split("  ")
        if hashlib.sha256((source.ROOT / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed dependency {path}. Rebuild from the frozen checkout.")


def se_bound(x, k):
    """Upper bound on sample SE, even ignoring the common permutation restriction.

    The sum of squares about the sample mean is no larger than about any fixed c.
    At most one triple can be chosen per device. Take the k largest per-device bounds.
    """
    lo, hi = x.min(1), x.max(1)

    def bound(c):
        furthest = np.maximum((lo - c) ** 2, (hi - c) ** 2)
        return sqrt(np.partition(furthest, -k)[-k:].sum() / (k * (k - 1)))

    return min(bound(c) for c in np.linspace(lo.min(), hi.max(), 101)) + 1e-12


def requests(cols, stops, t, seed):
    """Compare the union of measurements with a matched fixed46 request."""
    n = prefix(source.N, t)
    base = np.where(np.arange(48) < stops[:, None], TRIPLE_MASK[cols], 0)
    fixed = base.copy()
    fixed[:, :46] |= np.random.default_rng([seed, 916]).choice(MASK7, (len(stops), 46))
    audit = base.copy()
    audit[:, :n] = 511
    if not np.array_equal(COUNT[audit].sum(1), 9 * n + 3 * np.maximum(0, stops - n)):
        raise ArithmeticError("Reservation billing mismatch.")
    return fixed, audit


def invoice(mask, first):
    if mask.ndim != 2 or mask.shape[1] != 48:
        raise ValueError("Expected 48 distinct slots.")
    used = (mask != 0).sum(1)
    return np.column_stack([used, COUNT[mask].sum(1), LAST[mask].sum(1) + (first - 1) * used])


def draw(x, seed, n):
    ids, cols = prev.draw(len(x), seed, n)
    if ids.shape != (n, 48) or np.any(np.diff(np.sort(ids, axis=1), axis=1) == 0):
        raise ValueError("Invalid chip draw.")
    return ids, cols, x[ids, cols]


def scalar_check(pairs, ids, cols, z, t, k, bank):
    """Compare a physical draw with the existing one-at-a-time calculation."""
    n = prefix(len(pairs), t)
    # The old audit field is ignored by the external estimator. Supply zero as in test_range48.
    rows = [
        {"pairs_pct": pairs[i].tolist(), "triple": [v + 1 for v in boot.TRIPLES[c]], "mismatches": 0}
        for i, c in zip(ids[:n], cols[:n], strict=True)
    ]
    one = scalar.balanced({"prefix": rows, "continuation_pct": z[n:k].tolist()}, len(pairs), t, k)
    p, m, h = bank["balanced"]
    np.testing.assert_allclose(
        [one[v] for v in ("verification_pct", "robust_pct", "range_pct", "lower_pct", "upper_pct")],
        [p[0], bank["robust"][0][0], bank["range"][0][0], m[0] - h[0], m[0] + h[0]],
        atol=1e-10,
        rtol=0,
    )


def predict(pairs, f, ids, cols, z, t, k, check):
    """Only reached triple scores and reserved 36-pair averages enter the predictor."""
    n = prefix(len(f), t)
    if not np.all(prev.stops(z, t) == k):
        raise ValueError("Conditional allocation did not stop at the requested size.")
    bank = frozen.predictions(f[ids[:, :n]], z[:, :k], len(f), t, k)
    if check:
        scalar_check(pairs, ids[0], cols[0], z[0], t, k, bank)
    out = np.stack([np.column_stack(bank[m]) for m in METHODS], axis=1)
    if not np.isfinite(out).all() or np.any(out[:, :, 2] <= 0):
        raise ArithmeticError("Nonfinite output or nonpositive interval radius.")
    np.testing.assert_array_equal(out[:, 0, 1], out[:, 1, 1])
    np.testing.assert_allclose(out[:, 0, 2] - out[:, 1, 2], scalar.TRIM.get((t, k), 0), atol=1e-12)
    if (t, k) in RARE:
        np.testing.assert_array_equal(out[:, 0], out[:, 1])
    return out


def block_seed(seed, window, block, *, extra=False):
    if extra:
        return 100 * (seed + window) + 50 + block
    return 100 * seed + 10 * window + block


def ordinary(pairs, f, x, i, seed):
    results = defaultdict(list)
    attempts = defaultdict(list)
    costs = defaultdict(list)
    checked = set()
    for b in range(5):
        key = block_seed(seed, i, b)
        ids, cols, z = draw(x, key, BATCH)
        for t in TARGETS:
            ns = prev.stops(z, t)
            attempts[t].append(ns)
            mask = requests(cols, ns, t, key)
            costs[t].append(np.stack([invoice(m, source.WINDOWS[i][0]) for m in mask], axis=1))
            pred = np.empty((BATCH, len(METHODS), 3))
            for k in SIZES:
                r = ns == k
                if r.any():
                    pred[r] = predict(pairs, f, ids[r], cols[r], z[r], t, k, (t, k) not in checked)
                    checked.add((t, k))
            results[t].append(pred)
    return tuple({t: np.concatenate(v) for t, v in d.items()} for d in (results, attempts, costs))


def conditional(pairs, f, x, i, seed, wanted):
    """Bounded rejection from the exact ordinary joint law, without using its evaluation draws."""
    remaining = {key: CONDITIONAL for key in wanted}
    output = defaultdict(list)
    proposals = {}
    for b in range(PROPOSALS):
        if not remaining:
            break
        ids, cols, z = draw(x, block_seed(seed, i, b, extra=True), 2 * BATCH)
        for t in sorted({t for t, _ in remaining}):
            kstop = prev.stops(z, t)
            for key in list(remaining):
                if key[0] != t:
                    continue
                k = key[1]
                idx = np.flatnonzero(kstop == k)[: remaining[key]]
                if not len(idx):
                    continue
                output[key].append((ids[idx], cols[idx]))
                remaining[key] -= len(idx)
                if not remaining[key]:
                    proposals[key] = b * 2 * BATCH + int(idx[-1]) + 1
                    del remaining[key]
    bank = {}
    for key in wanted:
        proposals.setdefault(key, PROPOSALS * 2 * BATCH)
        if output[key]:
            ids, cols = (np.concatenate(arrays) for arrays in zip(*output[key], strict=True))
            bank[key] = predict(pairs, f, ids, cols, x[ids, cols], *key, True)
        else:
            bank[key] = np.empty((0, len(METHODS), 3))
    return bank, proposals


def metrics(bank, truth, family):
    for j, m in enumerate(METHODS):
        p, center, h = bank[:, j].T
        count = len(p)
        hits = int(np.sum(abs(center - truth) <= h))
        err = p - truth
        yield {
            "method": m,
            "trials": count,
            "hits": hits,
            "coverage_pct": 100 * hits / count if count else None,
            "low_pct": lower(hits, count, family) if count else None,
            "bias_pp": err.mean() if count else None,
            "abs_bias_pp": abs(err.mean()) if count else None,
            "rmse_pp": np.sqrt((err**2).mean()) if count else None,
            "width_pp": 2 * h.mean() if count else None,
        }


def classify(counts, impossible=False):
    if impossible:
        if any(counts):
            raise ValueError("Observed a stop excluded by the variance bound.")
        return "impossible"
    if not sum(counts):
        return "unobserved"
    return "complete" if min(counts) >= CONDITIONAL else "partial"


def check_rows(tables, tag, values, truth, status):
    family = 8 if tag["stop"] == "all" else 24
    target = "natural" if family == 8 else "stops"
    for row in metrics(values, truth, family):
        supported = status == "complete"
        passed = int(row["coverage_pct"] >= 95) if supported else None
        certified = int(row["low_pct"] >= 95) if supported else None
        tables[target].append(dict(**tag, status=status, **row, observed95=passed, lower95=certified))
    if tag["sample"] == "pooled" and status == "complete":
        errors = values[:, :2, 0] - truth
        meta = {"kind": "ordinary", "reached": len(values), "proposals": None, **tag}
        tables["paired"].append({**meta, **paired(errors, 32)})


def process(i, pairs, tables):
    if (
        pairs.shape != (source.N, 36)
        or not np.isfinite(pairs).all()
        or not np.all((0 <= pairs) & (pairs <= 100))
    ):
        raise ValueError("Invalid M3 pair table.")
    start, end = source.WINDOWS[i]
    window = f"{start:02d}_{end:02d}"
    f = pairs.mean(1)
    x = pairs[:, boot.TRIPLE_PAIRS].mean(2)
    np.testing.assert_allclose(f, x.mean(1), atol=1e-12, rtol=0)
    truth = f.mean()
    bounds = {k: se_bound(x, k) for k in SIZES[:2]}
    tables["frames"].append(
        {
            "window": window,
            "boards": len(f),
            "truth_pct": truth,
            "board_sd_pp": f.std(),
            "triple_min_pct": x.min(),
            "triple_max_pct": x.max(),
            "se24_bound_pp": bounds[24],
            "se36_bound_pp": bounds[36],
        }
    )
    obs = {s: ordinary(pairs, f, x, i, seed) for s, seed in SEEDS.items()}

    def counts(t, k):
        return [int((ns[t] == k).sum()) for _, ns, _ in obs.values()]

    def excluded(t, k):
        return any(bound <= t for j, bound in bounds.items() if j < k)

    wanted = [
        (t, k)
        for t in TARGETS
        for k in SIZES
        if not excluded(t, k) and ((t, k) in RARE or min(counts(t, k)) < CONDITIONAL)
    ]
    extra = {s: conditional(pairs, f, x, i, seed, wanted) for s, seed in SEEDS.items()}
    for t in TARGETS:
        for s, (bank, ns, _) in obs.items():
            for block, part in enumerate(np.split(bank[t], 5)):
                for m in metrics(part, truth, 8):
                    tables["blocks"].append(dict(window=window, target=t, sample=s, batch=block, **m))
        for sample in (*SEEDS, "pooled"):
            streams = tuple(SEEDS) if sample == "pooled" else (sample,)

            def combine(index, t=t, streams=streams):
                return np.concatenate([obs[s][index][t] for s in streams])

            bank, ns, bills = map(combine, range(3))
            label = {"window": window, "target": t, "sample": sample}
            check_rows(tables, dict(**label, stop="all"), bank, truth, "complete")
            for j, m in [(0, "fixed46"), (1, "robust"), (1, "balanced")]:
                bill = bills[:, j]
                boards, records, cycles = bill.mean(0)
                tables["cost"].append(
                    dict(
                        **label,
                        method=m,
                        trials=len(bill),
                        peak=bill[:, 0].max(),
                        boards=boards,
                        records=records,
                        cycles=cycles,
                    )
                )
            for k in SIZES:
                mask = ns == k
                reached = bank[mask]
                tag = dict(**label, stop=k)
                for row in metrics(reached, truth, 24):
                    tables["reached"].append(dict(**tag, **row))
                key = t, k
                if key in wanted:
                    banks = [extra[s][0][key] for s in streams]
                    selected = np.concatenate(banks)
                    proposals = sum(extra[s][1][key] for s in streams)
                    status = classify([len(b) for b in banks])
                    kind = "conditional"
                else:
                    selected = reached
                    proposals = None
                    status = classify([int((obs[s][1][t] == k).sum()) for s in streams], excluded(t, k))
                    kind = "ordinary"
                check_rows(
                    tables,
                    dict(**tag, kind=kind, reached=len(reached), proposals=proposals),
                    selected,
                    truth,
                    status,
                )


def jackknife(rows):
    # Drop the same one of ten allocation blocks across the eight natural-stop cells.
    def estimate(skip, method):
        cells = defaultdict(list)
        for r in rows:
            if r["method"] == method and (r["sample"], r["batch"]) != skip:
                cells[r["window"], r["target"]].append(r)
        if len(cells) != 8 or any(len(v) != 10 - int(skip is not None) for v in cells.values()):
            raise ValueError("Incomplete block table.")
        return np.array(
            [
                [
                    abs(fmean(b["bias_pp"] for b in v)),
                    sqrt(fmean(b["rmse_pp"] ** 2 for b in v)),
                    fmean(b["width_pp"] for b in v),
                ]
                for v in cells.values()
            ]
        ).mean(0)

    def delta(skip):
        return estimate(skip, "balanced") - estimate(skip, "robust")

    parts = np.stack([delta((s, j)) for s in SEEDS for j in range(5)])
    se = parts.std(0) * sqrt(len(parts) - 1)
    for j, key in enumerate(("abs_bias", "rmse", "width")):
        yield {
            "metric": key,
            "delta_pp": delta(None)[j],
            "mcse_pp": se[j],
            "min_delete_pp": parts[:, j].min(),
            "max_delete_pp": parts[:, j].max(),
        }


def summaries(tables):
    for sample in (*SEEDS, "pooled"):
        for m in METHODS:
            for g, view in [("natural", "natural"), ("stops", "stops"), *((k, "stops") for k in SIZES)]:
                group = [
                    r
                    for r in tables[view]
                    if r["method"] == m
                    and r["sample"] == sample
                    and (g in ("natural", "stops") or r["stop"] == g)
                ]
                ok = [r for r in group if r["status"] == "complete"]
                if len(group) != (24 if g == "stops" else 8):
                    raise ValueError("Missing planned conditions.")
                averages = {
                    k: fmean(r[k] for r in ok) if len(ok) == len(group) else None
                    for k in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct")
                }
                yield dict(
                    sample=sample,
                    group=g,
                    method=m,
                    planned=len(group),
                    complete=len(ok),
                    impossible=sum(r["status"] == "impossible" for r in group),
                    partial=sum(r["status"] == "partial" for r in group),
                    unobserved=sum(r["status"] == "unobserved" for r in group),
                    observed95=sum(r["observed95"] for r in ok),
                    lower95=sum(r["lower95"] for r in ok),
                    coverage_min=min((r["coverage_pct"] for r in ok), default=None),
                    low_min=min((r["low_pct"] for r in ok), default=None),
                    **averages,
                )


def totals(rows):
    for sample in (*SEEDS, "pooled"):
        for target in ("all", *TARGETS):

            def group(method, sample=sample, target=target):
                cells = [
                    r
                    for r in rows
                    if r["sample"] == sample
                    and r["method"] == method
                    and (target == "all" or r["target"] == target)
                ]
                if len(cells) != (8 if target == "all" else 2):
                    raise ValueError("Missing cost conditions.")
                return dict(
                    peak=max(r["peak"] for r in cells),
                    **{k: fmean(r[k] for r in cells) for k in ("boards", "records", "cycles")},
                )

            old = group("fixed46")
            for m in ("fixed46", "robust", "balanced"):
                value = group(m)
                yield dict(
                    sample=sample,
                    target=target,
                    method=m,
                    **value,
                    **{
                        k + "_saving_pct": 100 * (1 - value[k] / old[k])
                        for k in ("boards", "records", "cycles")
                    },
                )


def build(audit, matrices):
    verify_model()
    if len(matrices) != 2:
        raise ValueError("Both M3 windows are required.")
    tables = defaultdict(list)
    tables["audit"].append(audit)
    for i, pairs in enumerate(matrices):
        process(i, pairs, tables)
    tables["summary"] = list(summaries(tables))
    tables["savings"] = list(totals(tables["cost"]))
    tables["uncertainty"] = list(jackknife(tables["blocks"]))
    return tables


def write(tables):
    OUT.mkdir(exist_ok=True)
    for name, rows in tables.items():
        if not rows or any(isinstance(v, float) and not np.isfinite(v) for r in rows for v in r.values()):
            raise ValueError(f"Invalid {name} table.")
        with (OUT / (name + ".csv")).open("w", newline="") as f:
            out = csv.DictWriter(f, rows[0], lineterminator="\n")
            out.writeheader()
            out.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="Directory of M3 .tar.gz files")
    parser.add_argument("--download", action="store_true", help="Fetch all 154 archives (13.74 GB)")
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=4)
    args = parser.parse_args()
    verify_model()
    if args.download:
        source.fetch(args.data, args.workers)
    write(build(*source.load(args.data, args.workers)))
