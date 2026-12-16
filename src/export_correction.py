"""Fit automatic correction on historical XMC2015, then evaluate frozen models."""
from bisect import bisect_right
import csv
import json
import math
import random
from statistics import fmean

import numpy as np

import boot
import correction as c

TRAIN = 'XMC2015'
SPLITS = 20
DRAWS = 50000
SEED = boot.SEED


def fit(observations, truth):
    x = [o.se for o in observations]
    y = [o.mean-truth for o in observations]
    u, v = fmean(x), fmean(y)
    slope = math.fsum((a-u)*(b-v) for a, b in zip(x, y)) / math.fsum((a-u)**2 for a in x)
    return v-slope*u, slope


def limits(observations):
    """Five equal-frequency SE bins with an IQR envelope inside each bin."""
    ordered = sorted(p.se for p in observations)
    edges = [c.percentile(ordered, i/5) for i in range(1, 5)]
    samples = [[] for _ in range(5)]
    for p in observations:
        samples[bisect_right(edges, p.se)].append(p.iqr)
    bands = []
    for values in samples:
        values.sort()
        bands.append(dict(min_iqr=c.percentile(values, .01), max_iqr=c.percentile(values, .99)))
    return dict(edges=edges, min_se=min(ordered), max_se=max(ordered), bands=bands)


def source_splits(panel, full, target):
    """Within each split, learn coefficients and range limits on one half only."""
    for i in range(SPLITS):
        seed = SEED + 10000*2015 + i
        order = random.Random(seed).sample(range(len(panel)), len(panel))
        halves = (order[:len(order)//2], order[len(order)//2:])
        a, b = [[panel[j] for j in half] for half in halves]
        past = list(c.paths(a, target, 1000, seed+1000))
        held = list(c.paths(b, target, 1000, seed+2000))
        ranges = limits(past)
        for ref in (9, 101):
            train_mean, test_mean = ([c.nine_mean(a), c.nine_mean(b)] if ref == 9 else
                                     [fmean(full[j] for j in half) for half in halves])
            intercept, slope = fit(past, train_mean)
            gains = [[] for _ in range(5)]
            for p in held:
                group, reason = c.support(ranges, p)
                if reason == 'apply':
                    err = p.mean-test_mean
                    shift = intercept+slope*p.se
                    gains[group].append(2*shift*err-shift**2)
            for k, g in enumerate(gains):
                yield dict(target_rmse_pp=target, reference=ref, split=i, se_group=k+1,
                           paths=len(g), gain_pp2=fmean(g) if g else None, eligible=len(g)>=20)


def train():
    panel = boot.load_scores(TRAIN)['no_first']
    with np.load(boot.DATA/'xmc2015.npz', allow_pickle=False) as z:
        full = z['all_count'].astype(float)*100/(5050*boot.metadata(TRAIN)['bits'])
        counts = z['counts'][:, list(z['windows']).index('no_first')]
        np.testing.assert_allclose(np.mean(panel, axis=1), counts.mean(axis=1)*100/boot.metadata(TRAIN)['bits'])
    models = {9:{}, 101:{}}
    folds = []
    for target in c.TARGETS:
        past = list(c.paths(panel, target, DRAWS, SEED))
        envelope = list(c.paths(panel, target, 10000, SEED+101))
        checks = list(source_splits(panel, full, target))
        folds.extend(checks)
        for ref, truth in ((9, c.nine_mean(panel)), (101, fmean(full))):
            intercept, slope = fit(past, truth)
            by_stop = {n: fmean(p.mean for p in past if p.boards == n)-truth for n in boot.CHECKS}
            m = dict(history_pct=truth, intercept=intercept, slope=slope, by_stop=by_stop,
                     **limits(envelope))
            for k, band in enumerate(m['bands']):
                gains = [r['gain_pp2'] for r in checks if r['reference']==ref and
                         r['se_group']==k+1 and r['eligible']]
                wins = sum(g>0 for g in gains)
                band.update(eligible=len(gains), wins=wins, mean_gain_pp2=fmean(gains) if gains else None,
                            enabled=len(gains)>=10 and 2*wins>len(gains) and fmean(gains)>0)
            models[ref][target] = m
    return dict(source=TRAIN, window='no_first', trials=DRAWS, seed=SEED, models=models), folds


def save(name, rows):
    with (boot.ROOT/'results'/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def stress():
    """Re-score the same frozen policy for smaller, overlapping target populations."""
    with np.load(boot.DATA/'xmc2016.npz', allow_pickle=False) as z:
        full = z['all_count'].astype(float)*100/(5050*boot.metadata('XMC2016')['bits'])
        counts = z['counts'][:, list(z['windows']).index('no_first')]
    xmc = boot.load_scores('XMC2016')['no_first']
    np.testing.assert_allclose(np.mean(xmc, axis=1), counts.mean(axis=1)*100/boot.metadata('XMC2016')['bits'])
    for chip, panel, size, refs in [('XMC2016', xmc, 72, (101, 9)), ('STM32', c.calendar_panel(), 60, (9,))]:
        for split in range(SPLITS):
            seed = SEED + 3000 + split
            subset = random.Random(seed).sample(range(len(panel)), size)
            scores = [panel[i] for i in subset]
            for ref in refs:
                truth = c.nine_mean(scores) if ref == 9 else fmean(full[i] for i in subset)
                out, _ = c.evaluate(scores, truth, c.model_for(ref, .4), .4, 1000, seed+1000)
                yield dict(chip=chip, reference=ref, split=split, subset_seed=seed, size=size, **out)


def examples():
    directory = boot.ROOT/'examples'
    directory.mkdir(exist_ok=True)
    for name, panel in [('xmc2016', boot.load_scores('XMC2016')['no_first']),
                        ('stm32', c.calendar_panel())]:
        boards, slots = boot.draw(random.Random(SEED), len(panel))
        values = [round(panel[b][j], 7) for b, j in zip(boards, slots)]
        (directory/f'{name}_scores.json').write_text(json.dumps(values)+'\n', encoding='utf-8')


def export():
    bundle, folds = train()
    c.MODEL.write_text(json.dumps(bundle, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    save('correction_folds.csv', folds)
    results, details = [], []
    for chip, ref in [('XMC2016',101), ('XMC2016',9), ('STM32',9)]:
        for t in c.TARGETS:
            row, groups = c.benchmark(chip, ref, t, DRAWS, SEED)
            results.append(row)
            details.extend(dict(chip=chip, reference=ref, target_rmse_pp=t, **r) for r in groups)
    save('correction.csv', results)
    save('correction_conditions.csv', details)
    save('correction_stress.csv', list(stress()))
    examples()


if __name__ == '__main__':
    export()
