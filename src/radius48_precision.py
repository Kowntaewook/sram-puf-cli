"""Fixed follow-up for every additional legacy window. No optional stopping."""

import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import radius48_batch as batch
import radius48_source as src

FAMILY = 50 * (12 + 11)
BATCHES = 8
SIZE = 5000


def events(job):
    name, i, p, sizes, _, extra = job
    if name != "legacy51" or not extra:
        raise ValueError("Unexpected panel")
    frame = batch.design.Survey(p, sizes)
    rows = []
    for j, t in enumerate(batch.rule.PREFIX):
        decisions = frame.decisions(t)
        n = batch.rule.PREFIX[t]
        for event, stop in enumerate((24, 36, 48, 0)):
            if stop == 0 and n != 36:
                continue
            eligible = np.flatnonzero(decisions == stop if stop else decisions < 48)
            if not len(eligible):
                raise ValueError("Expected a reachable event")
            paid = max(n, stop)
            draws = []
            for block in range(BATCHES):
                rng = np.random.default_rng([16007001, i, j, event, block])
                ids = rng.choice(eligible, SIZE)
                draws.append(batch.paired(frame, ids, n, paid, rng)["radius48"])
            values = np.concatenate(draws, axis=1)
            stats = batch.prev.metrics(values, frame.truth, FAMILY)
            tag = {
                "source": name,
                "scenario": f"new_{i + 1:02}",
                "target": t,
                "pilot_triples": len(eligible),
                "family": FAMILY,
            }
            if stop:
                rows.append(dict(**tag, group="stops", stop=stop, **stats))
            if n != 36 or stop in (0, 48):
                rows.append(dict(**tag, group="paid", stop=paid, **stats))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--cache", action="store_true")
    args = parser.parse_args()
    jobs, _ = src.work(args.cache, args.workers)
    extra = [job for job in jobs if job[0] == "legacy51" and job[-1]]
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        for i, chunk in enumerate(pool.map(events, extra), 1):
            rows.extend(chunk)
            if i % 10 == 0:
                print(i, "of", len(extra), flush=True)
    if len(rows) != FAMILY:
        raise ValueError("Missing events")
    batch.method.OUT.mkdir(exist_ok=True)
    batch.write("precision", rows)
    print(len(rows), min(r["coverage_pct"] for r in rows), min(r["low_pct"] for r in rows))


if __name__ == "__main__":
    main()
