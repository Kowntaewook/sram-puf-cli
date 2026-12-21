"""Rebuild all paired assignments for independent alert and margin policies."""

import argparse
import csv
import hashlib
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import blend48_batch as base
import duet48 as rule
import duet48_design as design
import gate48_batch as previous

M = base.M
SEED = 140007001
MAIN = design.MAIN


def verify():
    previous.verify()
    for line in (base.ROOT / "validation/duet48.sha256").read_text().splitlines():
        digest, name = line.split()
        if hashlib.sha256((base.ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Unexpected input " + name)


def stream(job, rep):
    run = previous.stream(job, rep)
    if rep == 7:
        s, i, _, _, _, extra = job
        run.seed = SEED + base.baseline.OFFSETS[s] * 1000000 + 10000 * (i + 24 * extra)
        run.tag.update(panel="independent_extra" if extra else "independent")
    return run


def check_seeds(jobs):
    old = {stream(job, r).seed for job in jobs for r in range(2 if job[-1] else 0, 7)}
    new = {stream(job, 7).seed for job in jobs}
    if old & new or len(new) != len(jobs):
        raise ValueError("Overlapping stream seeds")


def conditional(run, f, j, n, b, stop, key, available, controls):
    if run.tag["repeat"] < 4:
        rng = run.rng(5, j, len(key), stop)
        return design.draw(f, rng.choice(available, base.prev.CONDITIONAL), n, b, rng, controls)
    draws = []
    for block in range(8):
        rng = run.rng(6, j, len(key), stop, block)
        draws.append(design.draw(f, rng.choice(available, 5000), n, b, rng, controls))
    bank = {m: np.concatenate([d[0][m] for d in draws], axis=1) for m in draws[0][0]}
    evidence = np.concatenate([d[1] for d in draws], axis=1) if controls else None
    return bank, evidence


def large(run, s, f, signals):
    for j, (t, n) in enumerate(rule.PREFIX.items()):
        k = f.decisions(t)
        ids = run.rng(3, j).integers(len(k), size=M)
        stops = k[ids]
        paid = np.maximum(n, stops)
        controls = len(f.sizes) >= 3 and run.tag["repeat"] >= 5
        ordinary = {m: np.empty((3, M)) for m in (MAIN + design.CONTROLS if controls else MAIN)}
        for b in np.unique(paid):
            idx = paid == b
            bank, _ = design.draw(f, ids[idx], n, int(b), run.rng(4, j, int(b)), controls)
            for m, v in bank.items():
                ordinary[m][:, idx] = v
        for m, v in ordinary.items():
            run.bill(s, m, t, stops, paid, 9 * n + 3 * (paid - n))
            run.score("mix", m, f.truth, v, target=t)
        cache = {}
        for group in ("stops", "paid"):
            event = k if group == "stops" else np.maximum(k, n)
            for stop in sorted({x if group == "stops" else max(x, n) for x in base.prev.DECISIONS}):
                available = np.flatnonzero(event == stop)
                idx = event[ids] == stop
                evidence = None
                if not len(available):
                    status = "unreachable"
                    bank = dict.fromkeys(ordinary)
                elif run.tag["repeat"] < 4 and stop == 48 and idx.sum() >= base.prev.MINIMUM:
                    status = "ordinary"
                    bank = {m: base.prev.sliced(v, idx) for m, v in ordinary.items()}
                else:
                    status = "conditional"
                    key = tuple(np.unique(k[available]))
                    if key not in cache:
                        cache[key] = conditional(run, f, j, n, max(stop, n), stop, key, available, controls)
                    bank, evidence = cache[key]
                if evidence is not None and group == "paid":
                    signals.append(
                        dict(
                            **run.tag,
                            source=s,
                            group=group,
                            target=t,
                            stop=stop,
                            boards=max(stop, n),
                            **design.observed_counts(bank, evidence, f.truth, int(np.ceil(0.05 * f.N))),
                        )
                    )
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
    s, _, p, sizes, count, extra = job
    f = design.Survey(p, sizes) if len(p) >= 48 else None
    cells, bills, signals = [], [], []
    for rep in range(2 if extra else 0, 8):
        run = stream(job, rep)
        if f is None:
            base.small(run, s, p)
            run.cells = [x for x in run.cells if x["method"] == "blend48"]
            run.cost = [x for x in run.cost if x["method"] == "blend48"]
            for items in (run.cells, run.cost):
                items[0].update(method="gate48")
                items.append(dict(items[0], method="duet48"))
        else:
            large(run, s, f, signals)
        for row in run.cells:
            row["source"] = s
            if rep >= 4:
                windows = 74 if count in (24, 50) else count
                row["family"] = windows * (1 if f is None else 4 if row["group"] == "natural" else 23)
                if row["supported"]:
                    row["low_pct"] = base.prev.m3.lower(row["hits"], row["trials"], row["family"])
        cells.extend(run.cells)
        bills.extend(run.cost)
    return cells, bills, signals


def write(name, rows):
    rows = iter(rows)
    first = next(rows)
    with (rule.OUT / (name + ".csv")).open("w", newline="") as file:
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
    jobs, _ = base.source.work(args.cache, args.workers)
    check_seeds(jobs)
    rows, cost, events = [], [], []
    with ProcessPoolExecutor(args.workers) as pool:
        for i, (cells, bills, signals) in enumerate(pool.map(process, jobs), 1):
            rows.extend(cells)
            cost.extend(bills)
            events.extend(signals)
            if i % 15 == 0:
                print(i, "of", len(jobs), flush=True)
    rule.OUT.mkdir(exist_ok=True)
    write("cells", rows)
    write("cost", cost)
    write("signals", events)
    write("savings", base.old.savings(cost))
    dims = ("panel", *base.old.summary.DIMS[1:], "stop")
    valid = rows
    all_rows = base.old.summaries([dict(x, stop="all") for x in valid], dims)
    levels = base.old.summaries([r for r in valid if r["stop"] != ""], dims)
    write("overall", [*all_rows, *levels])
    print(len(rows), len(cost), len(events), flush=True)


if __name__ == "__main__":
    main()
