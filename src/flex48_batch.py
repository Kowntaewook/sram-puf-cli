"""Matched validation of the frozen observed-variance survey."""

import argparse
import csv
import hashlib
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from statistics import fmean

import numpy as np

import block48
import external51
import external51_batch as old
import external51_study as prev
import flex48 as rule
import flex48_design as design
import flex48_source as src
import m3_48_source as m3
import taltech

M = prev.ORDINARY
OFFSETS = {"legacy51": 0, "scum": 2, "lpopi": 4, "mix57": 6, "mix66": 8, "m3": 10}
METHODS = ("pooled", "grouped", "narrow", "normal", "no_pool", "equal_scale", "flex48")
ROOT = src.ROOT


def array(data, key):
    expected = {
        "pairs": "e84a1fc3e17205959a339c1c1bfac931f4e6a2d2286526035f03720db1ff514b",
        "first": "cab7e86406434e11cd263bc96b5199518d2d74b6ad60f47e676d116b17c040eb",
        "second": "edaff2bbef70742935461af59b4dd9dcb95e81ba99972a8de3b47da9771b7c98",
    }
    if hashlib.sha256(data.tobytes()).hexdigest() != expected[key]:
        raise ValueError("Unexpected local input " + key)
    return data


def jobs(cache, workers):
    audit, new = src.build()
    if cache:
        with np.load(ROOT / "raw/external51_local/replay.npz", allow_pickle=False) as d:
            legacy = d["pairs"]
        with np.load(ROOT / "raw/m3_154_local/pair_rates.npz", allow_pickle=False) as d:
            panels = [d["first"], d["second"]]
    else:
        legacy = prev.build()[1]
        panels = m3.load(ROOT / "raw/m3", workers)[1]
    legacy = array(legacy, "pairs")
    panels = [array(p, key) for p, key in zip(panels, ("first", "second"), strict=True)]
    lock = taltech.verify()
    name, x, _ = next(taltech.load_panels(lock))
    p6 = (
        np.array(
            [
                [int(r[f"c{i + 2}_{j + 2}"]) for i, j in rule.PAIRS]
                for r in taltech.read_csv(taltech.DATA / "pairs.csv")
                if r["macro"] == name
            ]
        )
        * 100.0
        / 32768
    )
    if name != "SRAM_1024x32_m16" or p6.shape != (50, 36):
        raise ValueError("Expected P6")
    np.testing.assert_allclose(prev.triple_scores(p6), x, atol=1e-12, rtol=0)
    frames = [
        ("legacy51", legacy, (12, 7, 10, 22)),
        ("scum", new[:, :10], (10,)),
        ("lpopi", new[:, 10:], (6,)),
        (
            "mix57",
            np.concatenate([legacy[:, :19], new[:, :10], legacy[:, 29:], new[:, 10:]], axis=1),
            (12, 7, 10, 22, 6),
        ),
        ("mix66", [np.vstack([p6, new[0]])], (50, 10, 6)),
        ("m3", panels, (154,)),
    ]
    return audit, [(s, i, p, sizes, len(panel)) for s, panel, sizes in frames for i, p in enumerate(panel)]


def interval(point, h):
    return point, np.maximum(0.0, point - h), np.minimum(100.0, point + h)


def paired(f, ids, n, b, rng):
    # The unstratified comparator receives the same random ranks.
    ranks = deepcopy(rng).random((len(ids), f.N))
    pilots = f.pilots[ids]
    ranks[np.arange(len(ids))[:, None], pilots] = 2.0
    ref = deepcopy(rng)
    ref.random(ranks.shape)
    order = ref.permuted(np.broadcast_to(np.arange(b - 3), (len(ids), b - 3)), axis=1)
    stats, (_, col) = f.draw(ids, n, b, rng, check=True)
    pooled_ids = np.take_along_axis(ranks.argsort(1)[:, : b - 3], order, 1)
    values = f.y[pooled_ids]
    values[:, n - 3 :] = f.x[pooled_ids[:, n - 3 :], col]
    pooled = (f.y[pilots].sum(1) + (values * ((f.N - 3) / (b - 3))).sum(1)) / f.N
    h = block48.allocation("quota48", n, b)[1]
    bank = {
        "pooled": interval(pooled, h),
        "grouped": interval(stats[0], h),
        "narrow": interval(stats[0], block48.allocation("block48", n, b)[1]),
    }
    for method, width in design.intervals(stats, n, b).items():
        bank[method] = interval(stats[0], width)
    return bank


def run_small(run, s, p):
    n = len(p)
    ids = run.rng(1, 0).integers(36, size=(M, n, 6))
    data = p[np.arange(n)[:, None], ids]
    records = prev.m3.COUNT[np.bitwise_or.reduce(prev.MASKS[ids], axis=2)].sum(1)
    paid = np.full(M, n)
    point, h = design.small(data)
    for method, half in [("full6", h * prev.small.check_panel(n, 6) / rule.SMALL), ("flex48", h)]:
        result = interval(point, half) if method == "flex48" else (point, point - half, point + half)
        run.score(s, method, p.mean(), result)
        run.bill(s, method, "", paid, paid, records)


def large(run, s, f):
    for j, t in enumerate(rule.PREFIX):
        k = f.decisions(t)
        n = rule.PREFIX[t]
        ids = run.rng(3, j).integers(len(k), size=M)
        stops = k[ids]
        paid = np.maximum(n, stops)
        ordinary = {m: np.empty((3, M)) for m in METHODS}
        for b in np.unique(paid):
            idx = paid == b
            for m, result in paired(f, ids[idx], n, int(b), run.rng(4, j, int(b))).items():
                ordinary[m][:, idx] = result
        for m, result in ordinary.items():
            run.bill(s, m, t, stops, paid, 9 * n + 3 * (paid - n))
            run.score("mix", m, f.truth, result, target=t)
        cache = {}
        for group in ("stops", "paid"):
            events = k if group == "stops" else np.maximum(k, n)
            for stop in sorted({e if group == "stops" else max(e, n) for e in prev.DECISIONS}):
                b = max(stop, n)
                available = np.flatnonzero(events == stop)
                idx = events[ids] == stop
                if not len(available):
                    bank = dict.fromkeys(ordinary)
                    status = "unreachable"
                elif stop == 48 and idx.sum() >= prev.MINIMUM:
                    bank = {a: prev.sliced(v, idx) for a, v in ordinary.items()}
                    status = "ordinary"
                else:
                    key = tuple(np.unique(k[available]))
                    if key not in cache:
                        rng = run.rng(5, j, len(key), stop)
                        chosen = rng.choice(available, prev.CONDITIONAL)
                        cache[key] = paired(f, chosen, n, b, rng)
                    bank = cache[key]
                    status = "conditional"
                for m, result in bank.items():
                    run.score(
                        "mix",
                        m,
                        f.truth,
                        result,
                        group=group,
                        target=t,
                        stop=stop,
                        ordinary=int(idx.sum()),
                        status=status,
                        eligible=len(available),
                    )


def process(job):
    s, i, p, sizes, count = job
    rows, bills = [], []
    f = design.Survey(p, sizes) if len(p) >= 48 else None
    for r in (0, 1):
        run = prev.Replay(i, r)
        run.seed += OFFSETS[s] * 1000000
        if count < 20:
            run.nwin = count
        if f is None:
            run_small(run, s, p)
        else:
            large(run, s, f)
        for row in run.cells:
            row["source"] = s
        rows.extend(run.cells)
        bills.extend(run.cost)
    return rows, bills


def check_matched(rows, costs):
    for name, current, keys in [("cells", rows, ("group", "stop")), ("cost", costs, ())]:
        fields = ("method", "target", "scenario", "repeat", *keys)

        def key(r, fields=fields):
            return tuple(str(r[k]) for k in fields)

        frozen = {key(r): r for r in external51.read(name) if r["method"] in METHODS and r["source"] == "mix"}
        for row in current:
            if row["source"] != "legacy51" or row["method"] not in ("pooled", "grouped", "narrow"):
                continue
            ref = frozen.pop(key(row))
            for k, v in row.items():
                if k == "source" or str(v) == ref[k]:
                    continue
                if not abs(float(v) - float(ref[k])) < 1e-12:
                    raise ValueError(f"Mismatch {name} {key(row)} {k}")
        if frozen:
            raise ValueError("Missing comparisons")
    print("Matched legacy scores, stop counts and costs.", flush=True)


def write(name, rows):
    rows = list(rows)
    with (rule.OUT / (name + ".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def saving(rows):
    for tag, group in old.groupby(rows, old.DIMS[:-1]):
        boards = fmean(r["boards"] for r in group)
        records = fmean(r["records"] for r in group)
        small = tag["source"] in ("lpopi", "scum")
        yield dict(
            **tag,
            boards=boards,
            records=records,
            peak=max(r["peak"] for r in group),
            saved_boards_pct="" if small else 100 * (1 - boards / 48),
            saved_records_pct="" if small else 100 * (1 - records / 315),
        )


def diagnosis(rows):
    key = next(
        r
        for r in external51.read("diagnostic")
        if r["group"] == "stops"
        and r["scenario"] == "first_with_late"
        and r["method"] == "grouped"
        and r["target"] == "0.3"
        and r["stop"] == "36"
    )
    for r in rows:
        if (
            r["source"] == "legacy51"
            and r["group"] == "stops"
            and r["scenario"] == "first_with_late"
            and r["target"] == 0.3
            and r["stop"] == 36
        ):
            yield dict(
                **r,
                between_pp2=key["between_pp2"],
                within_pp2=key["within_pp2"],
                exact_rmse_pp=key["rmse_pp"],
                reference_design="grouped",
            )


def attribution(rows):
    for tag, group in old.groupby(rows, ("source", "repeat", "group", "scenario", "target", "stop")):
        scores = {r["method"]: r for r in group if r["supported"]}
        if not scores:
            continue
        candidate = scores.pop("flex48")
        for ref, r in scores.items():
            yield dict(**tag, control=ref, **{k: candidate[k] - r[k] for k in old.SCORES})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--legacy-cache", action="store_true")
    options = parser.parse_args()
    audit, work = jobs(options.legacy_cache, options.workers)
    rows, bills = [], []
    with ProcessPoolExecutor(options.workers) as pool:
        for i, (a, b) in enumerate(pool.map(process, work), 1):
            rows.extend(a)
            bills.extend(b)
            if i % 12 == 0:
                print(i, "/", len(work), flush=True)
    check_matched(rows, bills)
    rule.OUT.mkdir(exist_ok=True)
    write("audit", audit)
    write("cells", rows)
    write("cost", bills)
    write("savings", saving(bills))
    write("diagnosis", diagnosis(rows))
    write("summary", old.summaries(rows))
    fields = (*old.DIMS[1:], "stop")
    write(
        "overall",
        [
            *old.summaries([dict(r, stop="all") for r in rows], fields),
            *old.summaries([r for r in rows if r["stop"] != ""], fields),
        ],
    )
    write("attribution", attribution(rows))


if __name__ == "__main__":
    main()
