"""Locked finite-population experiment. No fitting or additional billing."""

import argparse
import csv
import hashlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

import blend48 as method
import blend48_design as design
import external51_study as prev
import flex48_batch as baseline
import radius48_batch as old
import radius48_source as source

ROOT = Path(__file__).resolve().parents[1]
M = prev.ORDINARY
SEED = 20807001
MAIN = ("radius48", "blend48")
METHODS = ("radius48", "base_only", "no_pool", "pool_relief", "no_guard", "blend48")


def verify():
    for line in (ROOT / "validation/blend48.sha256").read_text().splitlines():
        digest, name = line.split()
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Unexpected input " + name)


def small(run, s, p):
    ids = run.rng(1, 0).integers(36, size=(M, len(p), 6))
    data = p[np.arange(len(p))[:, None], ids]
    records = prev.m3.COUNT[np.bitwise_or.reduce(prev.MASKS[ids], axis=2)].sum(1)
    paid = np.full(M, len(p))
    point, h = old.design.small(data)
    for k, z in zip(MAIN, (old.method.SMALL, method.SMALL), strict=True):
        run.score(s, k, p.mean(), baseline.interval(point, z * (h / old.rule.SMALL)))
        run.bill(s, k, "", paid, paid, records)


def conditional(run, f, j, n, b, stop, key, available, controls):
    if controls:
        rng = run.rng(5, j, len(key), stop)
        return design.paired(f, rng.choice(available, prev.CONDITIONAL), n, b, rng, True)
    draws = []
    for block in range(8):
        rng = run.rng(6, j, len(key), stop, block)
        draws.append(design.paired(f, rng.choice(available, 5000), n, b, rng, False))
    return {m: np.concatenate([d[m] for d in draws], axis=1) for m in MAIN}


def large(run, s, f, controls):
    for j, (t, n) in enumerate(method.PREFIX.items()):
        k = f.decisions(t)
        ids = run.rng(3, j).integers(len(k), size=M)
        stops = k[ids]
        paid = np.maximum(n, stops)
        ordinary = {m: np.empty((3, M)) for m in (METHODS if controls else MAIN)}
        for b in np.unique(paid):
            idx = paid == b
            for m, v in design.paired(f, ids[idx], n, int(b), run.rng(4, j, int(b)), controls).items():
                ordinary[m][:, idx] = v
        for m, v in ordinary.items():
            run.bill(s, m, t, stops, paid, 9 * n + 3 * (paid - n))
            run.score("mix", m, f.truth, v, target=t)
        cache = {}
        for group in ("stops", "paid"):
            event = k if group == "stops" else np.maximum(k, n)
            for stop in sorted({x if group == "stops" else max(x, n) for x in prev.DECISIONS}):
                available = np.flatnonzero(event == stop)
                idx = event[ids] == stop
                if not len(available):
                    status = "unreachable"
                    bank = dict.fromkeys(ordinary)
                elif controls and stop == 48 and idx.sum() >= prev.MINIMUM:
                    status = "ordinary"
                    bank = {m: prev.sliced(v, idx) for m, v in ordinary.items()}
                else:
                    status = "conditional"
                    key = tuple(np.unique(k[available]))
                    if key not in cache:
                        cache[key] = conditional(run, f, j, n, max(stop, n), stop, key, available, controls)
                    bank = cache[key]
                for m, v in bank.items():
                    run.score(
                        "mix",
                        m,
                        f.truth,
                        v,
                        group=group,
                        target=t,
                        stop=stop,
                        ordinary=int(idx.sum()),
                        status=status,
                        eligible=len(available),
                    )


def process(job):
    s, i, p, sizes, count, extra = job
    f = design.Survey(p, sizes) if len(p) >= 48 else None
    cells, bills = [], []
    for rep in (2, 3, 4) if extra else (0, 1, 2, 3, 4):
        run = prev.Replay(0 if extra else i, rep % 2)
        controls = rep < 4
        run.seed += baseline.OFFSETS[s] * 1000000 + (20000000 if rep >= 2 else 0)
        if extra:
            run.seed += 20000000 + 10000 * i
            run.tag.update(phase="additional", scenario=f"new_{i + 1:02}")
            run.nwin = count
        elif count < 20:
            run.nwin = count
        if not controls:
            run.seed = SEED + baseline.OFFSETS[s] * 1000000 + 10000 * (i + 24 * extra)
        panel = (
            ("new_windows" if extra else ("replay" if rep < 2 else "fresh"))
            if controls
            else ("check_extra" if extra else "check")
        )
        run.tag.update(panel=panel, repeat=rep)
        if f is None:
            small(run, s, p)
        else:
            large(run, s, f, controls)
        for row in run.cells:
            row["source"] = s
            if not controls:
                # All planned windows and both conditional views form a single family per source.
                windows = 74 if count in (24, 50) else count
                row["family"] = windows * (1 if f is None else 4 if row["group"] == "natural" else 23)
                if row["supported"]:
                    row["low_pct"] = prev.m3.lower(row["hits"], row["trials"], row["family"])
        cells.extend(run.cells)
        bills.extend(run.cost)
    return cells, bills


def write(name, rows):
    rows = iter(rows)
    first = next(rows)
    with (method.OUT / (name + ".csv")).open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(first), lineterminator="\n")
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cache", action="store_true")
    args = parser.parse_args()
    verify()
    jobs, _ = source.work(args.cache, args.workers)
    rows, cost = [], []
    with ProcessPoolExecutor(args.workers) as pool:
        for i, (cells, bills) in enumerate(pool.map(process, jobs), 1):
            rows.extend(cells)
            cost.extend(bills)
            if i % 15 == 0:
                print(i, "of", len(jobs), flush=True)
    method.OUT.mkdir(exist_ok=True)
    write("cells", rows)
    write("cost", cost)
    write("savings", old.savings(cost))
    dims = ("panel", *old.summary.DIMS[1:], "stop")
    all_rows = old.summaries([dict(x, stop="all") for x in rows], dims)
    levels = old.summaries([x for x in rows if x["stop"] != ""], dims)
    write("overall", [*all_rows, *levels])
    print(len(rows), len(cost), flush=True)


if __name__ == "__main__":
    main()
