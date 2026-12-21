"""Post-hoc probability of sampling at most one top-ranked board, given a 48 stop."""

import argparse
from functools import lru_cache
from math import ceil, comb

import numpy as np

import gate48_batch as batch


@lru_cache(maxsize=16384)
def sparse_probability(top_size, remaining, quota, top):
    """Convolve the zero- and one-success terms of each stratum's hypergeometric law."""
    pilots = top_size - sum(top)
    if pilots > 1:
        return 0.0
    zero, one = 1.0, 0.0
    for m, q, k in zip(remaining, quota, top, strict=True):
        den = comb(m, q)
        p0 = comb(m - k, q) / den
        p1 = k * comb(m - k, q - 1) / den if q else 0.0
        zero, one = zero * p0, one * p0 + zero * p1
    return zero + (one if pilots == 0 else 0.0)


def support(job):
    source, _, panel, sizes, _, _ = job
    if len(sizes) < 3:
        return
    f = batch.design.Survey(panel, sizes)
    choices = {t: f.decisions(t) == 48 for t in batch.rule.PREFIX}
    if not any(np.any(x) for x in choices.values()):
        return
    remaining, quota = f.layout(48)
    top_size = ceil(0.05 * f.N)
    top = np.argsort(-f.y, kind="stable")[:top_size]
    groups = np.bincount(f.labels[top], minlength=len(sizes))
    flags = np.zeros((f.N, len(sizes)), dtype=int)
    flags[top, f.labels[top]] = 1
    left = groups - flags[f.pilots].sum(1)
    unique, idx = np.unique(np.column_stack([remaining, quota, left]), axis=0, return_inverse=True)
    probs = np.array([sparse_probability(top_size, *(tuple(q) for q in np.split(row, 3))) for row in unique])
    label = batch.stream(job, 5).tag["scenario"]
    for target, mask in choices.items():
        if mask.any():
            missing = remaining[mask] - quota[mask]
            yield {
                "source": source,
                "scenario": label,
                "target": target,
                "boards": 48,
                "pilots": int(mask.sum()),
                "top_by_group": " ".join(map(str, groups)),
                "max_omissions_by_group": " ".join(map(str, missing.max(0))),
                "exact_sparse_pct": 100 * probs[idx.ravel()[mask]].mean(),
            }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true")
    args = parser.parse_args()
    batch.verify()
    jobs, _ = batch.base.source.work(args.cache, 1)
    batch.rule.OUT.mkdir(exist_ok=True)
    batch.write("support", (row for job in jobs for row in support(job)))
