"""Enumerate all five-board samples and replay them alongside the 47-read design."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np

import balance48_study as study

rule, prior = study.rule, study.prior
SETS = np.array(list(combinations(range(10), 5)))
BITS = 1 << np.arange(10)


def census(v, truth=None):
    """Tabulate outcomes for all unordered sets without revealing individual scores."""
    if truth is None:
        truth = v.mean()
    trip = np.zeros((3, len(SETS)))
    flag = np.zeros(len(SETS), dtype=bool)
    for j, ids in enumerate(SETS):
        flag[j] = v[ids].max() > rule.old.THRESHOLD
        try:
            out = rule.complete(v[ids].tolist())
        except ValueError:
            trip[:, j] = 0, 0, 45
        else:
            trip[:, j] = out['verification_pct']-truth, out['width_pp']/2, 45
    return trip, flag


def exact(tag, trip, flag):
    rows = []
    for label, mask in [('all', np.ones(len(SETS), bool)), ('flag', flag), ('clear', ~flag)]:
        if not mask.any():
            continue
        err, half, _ = trip[:, mask]
        hits = (half > 0) & (abs(err) <= half)
        rows.append(dict(panel=tag, group=label, sets=len(err), hits=int(hits.sum()),
                         coverage_pct=100*hits.mean(), invalid=int((half <= 0).sum()),
                         width_pp=2*half.mean(), bias_pp=err.mean(), rmse_pp=np.sqrt(np.mean(err**2)),
                         min_margin_pp=np.min(abs(half-abs(err)))))
    return rows


def assignments(v, seed, count):
    # Replay precisely the same board and position stream as transfer48_replay.blind.
    lookup = np.full(1024, -1, dtype=int)
    lookup[BITS[SETS].sum(1)] = np.arange(len(SETS))
    rng = np.random.default_rng([seed, 10, 903])
    i, j, k = prior.POSITIONS
    indices, detected = [], []
    for off in range(0, count, 5000):
        n = min(count-off, 5000)
        boards = rng.permuted(np.broadcast_to(np.arange(10), (n, 10)), axis=1)
        cols = rng.permuted(np.broadcast_to(np.arange(9), (n, 9)), axis=1)
        scores = v[boards[:, i], prior.PAIR_INDEX[cols[:, j], cols[:, k]]]
        detected.append((scores > rule.old.THRESHOLD).any(1))
        indices.append(lookup[BITS[boards[:, :5]].sum(1)])
    return np.concatenate(indices), np.concatenate(detected)


def evaluate(job, count=400000):
    tag, v, _ = job
    table, flag = census(v)
    rows, failures, draws = [], [], []
    for sample, seed in study.SEEDS.items():
        ids, alarm = assignments(v, seed, count)
        draws.append((prior.blind(v, seed, count), table[:, ids], alarm))
    pooled = tuple(np.concatenate(a, axis=-1) for a in zip(*draws))
    for sample, (blind, complete, alarm) in zip([*study.SEEDS, 'pooled'], [*draws, pooled]):
        for name, trip in [('blind', blind), ('complete', complete)]:
            stats = prior.uno.old.metrics(trip, blind)
            stats['peak'] = 10 if name == 'blind' else 5
            rows.append(dict(sample=sample, panel=tag, method=name, **stats,
                             full_pairs=len(prior.POSITIONS[0]) if name == 'blind' else 180))
        for group, mask in [('flag', alarm), ('clear', ~alarm)]:
            if mask.any():
                err, half, _ = blind[:, mask]
                valid = half > 0
                failures.append(dict(sample=sample, panel=tag, group=group, trials=len(err),
                                     invalid=int((~valid).sum()), bias_pp=err.mean(),
                                     coverage_pct=100*((abs(err) <= half) & valid).mean(),
                                     estimate_low_pct=100*((err < -half) & valid).mean(),
                                     estimate_high_pct=100*((err > half) & valid).mean()))
    # Exploratory sensitivity only. Keep the unrounded reference for scoring.
    sensitivity = []
    for decimals in (3, 2, 1, 0):
        rounded, marked = census(v.round(decimals), truth=v.mean())
        sensitivity.append(dict(decimals=decimals, **exact(tag, rounded, marked)[0]))
    return rows, failures, exact(tag, table, flag), sensitivity


def run(path, workers):
    study.verify()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(evaluate, prior.uno.frames(path)))
    for name, parts in zip(('uno', 'flags', 'exact', 'rounding'), zip(*results)):
        study.write(name, [row for part in parts for row in part])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    run(args.archive, args.workers)
