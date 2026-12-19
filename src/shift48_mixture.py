"""Evaluate the three pilot compositions and four matched-size checks on new draws."""

import argparse
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import shift48_external as rule
import strata48_replay as replay
from shift48_study import write
from variance48_mixture import frames_after
from variance48_replay import extra as comparators


def matched(frames, labels, change):
    if change in rule.CHANGES[:3]:
        yield from frames_after(frames, labels, change)
        return
    # Always remove the same chip IDs in the two windows.
    f = frames[0][0]
    eligible = {
        'mixed20': (f < 1) | ((f >= 6) & (f < 9)),
        'random20': np.ones(len(f), bool),
        'low20': f < 1,
        'middle20': (f >= 1) & (f < 3),
        'upper20': (f >= 6) & (f < 9),
    }[change]
    rng = np.random.default_rng(20302191 + rule.FOLLOW.index(change))
    keep = np.ones(len(f), bool)
    if change == 'mixed20':
        for band in (f < 1, (f >= 6) & (f < 9)):
            keep[rng.choice(np.flatnonzero(band), 10, replace=False)] = False
    else:
        keep[rng.choice(np.flatnonzero(eligible), 20, replace=False)] = False
    for scores, x in frames:
        yield (scores[keep], x[keep]), np.bincount(labels[keep])


def observed(y, z, t, k):
    if z.shape[1] != k or y.shape[1] != rule.PREFIX[t]:
        raise ValueError('Use only reserved chips and reached triples.')
    obs = np.column_stack((y, z[:, y.shape[1] :]))
    low = (obs < 1).mean(1)
    after = (y[:, k:] < 1).mean(1) if k < y.shape[1] else low
    terms = rule.features(obs.mean(1), low, (y >= 9).mean(1), (obs < 3).mean(1), after, t, k)
    return obs, terms


def extra(y, z, total, t, k):
    for row in comparators(y, z, total, t, k, followup=True):
        if row[0] in ('partial', 'partial_stop'):
            yield row
    obs, terms = observed(y, z, t, k)
    point = np.clip(rule.estimate(terms), obs.min(1), obs.max(1))
    yield 'mix', point, point, np.full(len(y), rule.radius(total, t, k))


def followup(y, z, total, t, k):
    yield from extra(y, z, total, t, k)
    obs, terms = observed(y, z, t, k)
    terms = rule.extended(terms, ((obs >= 6) & (obs < 9)).mean(1), t, k)
    point = np.clip(rule.estimate(terms, rule.TILT), obs.min(1), obs.max(1))
    yield 'tilt', point, point, np.full(len(y), rule.radius(total, t, k))


def ablation(y, z, total, t, k):
    yield from followup(y, z, total, t, k)
    obs, base = observed(y, z, t, k)
    extended = rule.extended(base, ((obs >= 6) & (obs < 9)).mean(1), t, k)
    for m, terms, coef in (('mix_free', base, rule.COEFFICIENTS), ('tilt_free', extended, rule.TILT)):
        point = np.clip(rule.estimate(terms, coef), 0.0, 100.0)
        yield m, point, point, np.full(len(y), rule.radius(total, t, k))


def run(path, workers, follow=False, free=False):
    replay.prev.verify()
    audit, first, later = replay.prev.authentimem(path)
    makers = [r['maker'] for r in audit]
    if makers != sorted(makers):
        raise ValueError('Inventory order changed.')
    labels = np.repeat(np.unique(makers, return_inverse=True)[1], [r['devices'] for r in audit])
    frames = [replay.prev.prepare(a)[:2] for a in (first, later)]
    tables = defaultdict(list)
    base_seed = 20302611 if free else 20302311 if follow else 20301911
    follow = follow or free
    output = 'ablation' if free else 'followup' if follow else 'mixture'
    for j, name in enumerate(rule.FOLLOW if follow else rule.CHANGES):
        data, inventory = zip(*matched(frames, labels, name), strict=True)

        def save(key, rows, name=name, data=data):
            sizes = {l: len(pair[0]) for l, pair in zip(replay.LABELS, data, strict=True)}
            tables[key].extend(dict(change=name, total=sizes[r['panel']], **r) for r in rows)

        plan = SimpleNamespace(
            seeds={'fresh': base_seed + 20 * j, 'confirm': base_seed + 10 + 20 * j},
            methods=('partial', 'partial_stop', 'mix')
            + (('tilt',) if follow else ())
            + (('mix_free', 'tilt_free') if free else ()),
            extra=ablation if free else followup if follow else extra,
            write=save,
        )
        replay.replay(data, inventory, workers, 'adaptive', plan, batches=5, count=3000)
        print('Scored', name, flush=True)
    for key, rows in tables.items():
        write(key.replace('external', output), rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=2)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--follow', action='store_true')
    mode.add_argument('--ablation', action='store_true')
    args = parser.parse_args()
    run(args.data, args.workers, args.follow, args.ablation)
