"""Supplementary rank diagnostics after the freeze. No labels are passed to prediction."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

import numpy as np

import recall48_batch as batch

IDENTITY = ("repeat", "source", "scenario", "target")


def probability(f, top, available):
    """Exact chance of omitting at least two of three, averaging over eligible pilot triples."""
    left, q = (v[available] for v in f.layout(48))
    pilots = f.pilots[available]

    def joint(indices):
        # Conditional on a pilot triple, each group's omissions are a simple random sample.
        p = np.ones(len(available))
        seen = {}
        for unit in indices:
            group = f.labels[unit]
            count = seen.get(group, 0)
            remaining = left[:, group] - count
            missing = remaining - q[:, group]
            p *= np.maximum(0, missing) / np.maximum(1, remaining)
            p[(pilots == unit).any(1)] = 0.0
            seen[group] = count + 1
        return p

    # The three pair events count a triple omission three times.
    return float((sum(joint(pair) for pair in combinations(top, 2)) - 2 * joint(top)).mean())


def process(job):
    s, _, p, sizes, _, _ = job
    f = batch.design.Survey(p, sizes)
    items = []
    for j, (t, n) in enumerate(batch.rule.PREFIX.items()):
        available = np.flatnonzero(f.decisions(t) == 48)
        for rep in (7, 8):
            run = batch.stream(job, rep)
            bank, info = batch.conditional(run, f, j, n, 48, 48, (48,), available, True)
            top = np.argsort(-f.y, kind="stable")[:3]
            if not info[0].all():
                raise ArithmeticError("Eligibility differs from the exact event")
            risk = probability(f, top, available)
            flag = info[3].astype(bool)
            sparse = info[-1] <= 1
            masks = {
                "detected": sparse & flag,
                "undetected": sparse & ~flag,
                "false_alarm": ~sparse & flag,
                "quiet": ~sparse & ~flag,
            }
            row = {
                "repeat": rep,
                "source": s,
                "scenario": run.tag["scenario"],
                "target": t,
                "top_groups": "-".join(str(i + 1) for i in sorted(f.labels[top])),
                "exact_sparse_pct": 100 * risk,
                "trials": len(flag),
            }
            for label, mask in masks.items():
                row[label] = int(mask.sum())
                for name in ("duet48", "trim_only", "recall48"):
                    _, lo, hi = bank[name]
                    hit = (lo <= f.truth) & (hi >= f.truth) & (hi > lo)
                    row[label + "_" + name] = int((mask & hit).sum())
            items.append(row)
    return items


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--cache", action="store_true")
    args = parser.parse_args()
    batch.verify()
    jobs, _ = batch.base.source.work(args.cache, args.workers)
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        for i, items in enumerate(pool.map(process, [j for j in jobs if j[0] == "mix57"]), 1):
            rows.extend(items)
            if i % 15 == 0:
                print(i, flush=True)
    batch.rule.OUT.mkdir(exist_ok=True)
    batch.write("tail", rows)
    print(len(rows))


if __name__ == "__main__":
    main()
