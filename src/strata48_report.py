"""Paired effects, gaps, external coverage and accounting by actual stop."""

from collections import defaultdict
from functools import cache
from math import sqrt
from statistics import NormalDist, fmean

import residual48_report as prev
from residual48_report import bias_bounds, by_cell, counts, key, load_csv
from residual48_report import display as display
from strata48_method import METHODS, OUT, PANELS, models

ALL = ('protected', *METHODS)
SIZES = dict(complete=176, deletion=1760, holdout=8, supplement=1872)


def read(name):
    return load_csv(name, OUT)


@cache
def groups():
    old = prev.groups()
    rows = [r for r in prev.read('diagnosis', True) if r['family'] == 'complete']
    losses = {key(r) for r in rows if max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0}
    wins = {key(r) for r in rows if min(r['abs_gain_pp'], r['rmse_gain_pp']) > 0}
    if len(losses) != 4 or len(wins) != 119 or len(rows) != 176:
        raise ValueError('The previous study changed.')
    return dict(
        total=old['total'],
        loss2016=losses,
        loss2015=old['loss4'],
        prior119=wins,
        other172=old['total'] - losses,
        **{g: old[g] for g in ('core128', 'rare', *PANELS)}
    )


def historical():
    for r in prev.read('diagnosis', True):
        if key(r) not in groups()['loss2016']:
            continue
        change = r['bias_pp'] ** 2 - r['previous_bias'] ** 2
        mse = r['rmse_pp'] ** 2 - r['previous_rmse'] ** 2
        yield dict(
            r,
            shift_pp=r['bias_pp'] - r['previous_bias'],
            bias_squared_change=change,
            variance_change=mse - change,
            mse_change=mse,
        )


def gap_history():
    data = prev.read('sensitivity', True)
    for p in PANELS:
        subset = [r for r in data if r['training'] == p and r['omitted'] != 'none']
        for o in sorted({r['omitted'] for r in subset}):
            a, b = [r for r in subset if r['omitted'] == o]
            if (a['method'], b['method']) != ('protected', 'residual'):
                raise ValueError('Unknown comparator.')
            yield dict(
                training=p,
                omitted=o,
                **{k: a[k] for k in ('train_rmse', 'eval_rmse', 'gap_rmse')},
                **{k + '_change': b[k] - a[k] for k in ('train_rmse', 'eval_rmse', 'gap_rmse')},
                refined_gap=b['gap_rmse']
            )


def diagnosis(rows, family, methods=METHODS):
    size = SIZES[family]
    bank = by_cell(rows, 'pooled')
    if len(bank) != size:
        raise ValueError('Incomplete paired comparison.')
    z = NormalDist().inv_cdf(1 - 0.05 / (2 * size))
    zb = NormalDist().inv_cdf(1 - 0.05 / (4 * size))
    for (o, p, t, k), block in bank.items():
        a, b = (block[m] for m in methods)
        n = b['trials']
        lo, hi = bias_bounds(a, dict(b, diff_second=a['diff_second']), zb)
        dm = a['rmse_pp'] ** 2 - b['rmse_pp'] ** 2
        radius = z * sqrt(max(0.0, a['mse_diff_second'] - dm**2) / (n - 1))
        yield dict(
            family=family,
            panel=p,
            target=t,
            stop=k,
            training=b['training'],
            omitted=o,
            trials=n,
            previous_bias=a['bias_pp'],
            bias_pp=b['bias_pp'],
            previous_rmse=a['rmse_pp'],
            rmse_pp=b['rmse_pp'],
            coverage_pct=b['coverage_pct'],
            abs_gain_pp=abs(a['bias_pp']) - abs(b['bias_pp']),
            gain_lower_pp=lo,
            gain_upper_pp=hi,
            rmse_gain_pp=a['rmse_pp'] - b['rmse_pp'],
            mse_gain_lower=dm - radius,
            mse_gain_upper=dm + radius,
        )


def measures(rows):
    return dict(
        cells=len(rows),
        abs_bias_pp=fmean(abs(r['bias_pp']) for r in rows),
        rmse_pp=fmean(r['rmse_pp'] for r in rows),
        width_pp=fmean(r['width_pp'] for r in rows),
        coverage_mean=fmean(r['coverage_pct'] for r in rows),
        coverage_min=min(r['coverage_pct'] for r in rows),
        simultaneous_min=min(r['simultaneous_low_pct'] for r in rows),
        observed95=sum(r['coverage_pct'] >= 95 for r in rows),
        simultaneous95=sum(r['simultaneous_low_pct'] >= 95 for r in rows),
        invalid=sum(r['invalid'] for r in rows),
    )


def summary(rows, family):
    for sample in ('fresh', 'confirm', 'pooled'):
        bank = by_cell(rows, sample)
        if len(bank) != SIZES[family] or any(set(cols) != set(ALL) for cols in bank.values()):
            raise ValueError('Incomplete replay.')
        if family in ('complete', 'deletion'):
            sets = {g: [v for k, v in bank.items() if k[1:] in keys] for g, keys in groups().items()}
        else:
            sets = dict(total=list(bank.values()))
            if family == 'supplement':
                sets['initial'] = [v for k, v in bank.items() if k[1][8:] == 'block_01']
                sets['full'] = [v for k, v in bank.items() if k[0] == 'none']
                sets['deleted'] = [v for k, v in bank.items() if k[0] != 'none']
        for group, block in sets.items():
            for method in ALL:
                wins, losses = counts(block, method, 'refined')
                a, b = counts(block, method, 'protected')
                yield dict(
                    sample=sample,
                    family=family,
                    group=group,
                    method=method,
                    **measures([m[method] for m in block]),
                    both=wins,
                    both_worse=losses,
                    vs_protected_wins=a,
                    vs_protected_losses=b
                )


def sensitivity(data, training=None, methods=ALL):
    """Use only keys included in the source refit. Always score the opposite 64 core keys."""
    core = groups()['core128']
    train = by_cell(read('training') if training is None else training, 'pooled')
    test = by_cell(data, 'pooled')
    for source in PANELS:
        for o, params in models()[source].items():
            src = {k for k in core if k[0][:7] == source and k[0][8:] != o}
            dst = {k for k in core if k[0][:7] != source}
            if {k[1:] for k in train if k[0] == o and k[1][:7] == source} != src or len(dst) != 64:
                raise ValueError('Incorrect training split.')
            for m in methods:

                def errors(bank, keys, o=o, m=m, source=source):
                    rows = [bank[(o, *k)][m] for k in sorted(keys, key=str)]
                    if any(r['training'] != source for r in rows):
                        raise ValueError('Incorrect source.')
                    return fmean(abs(r['bias_pp']) for r in rows), fmean(r['rmse_pp'] for r in rows)

                a, b = errors(train, src)
                c, d = errors(test, dst)
                yield dict(
                    training=source,
                    omitted=o,
                    method=m,
                    cells=len(src),
                    blend_skew=params['blend_transfer'][61],
                    train_bias=a,
                    train_rmse=b,
                    eval_bias=c,
                    eval_rmse=d,
                    gap_bias=abs(a - c),
                    gap_rmse=abs(b - d),
                )


def budgets(cost=None):
    groups = defaultdict(list)
    for r in read('cost') if cost is None else cost:
        groups[r['panel'][:7], r['method']].append(r)
    for (p, m), block in groups.items():
        n = sum(r['trials'] for r in block)
        yield dict(
            panel=p,
            method=m,
            trials=n,
            unit=block[0]['unit'],
            peak=max(r['peak'] for r in block),
            **{
                k: sum(r[k] * r['trials'] for r in block) / n
                for k in ('boards', 'cycles', 'records', 'cost', 'added')
            }
        )


def gaps(data, methods=ALL):
    for p in PANELS:
        for m in methods:
            part = [r for r in data if r['training'] == p and r['omitted'] != 'none' and r['method'] == m]
            if len(part) != 10:
                raise ValueError('Incomplete source fits.')
            yield dict(
                training=p,
                method=m,
                **{k: fmean(r[k] for r in part) for k in ('gap_bias', 'gap_rmse', 'eval_bias', 'eval_rmse')},
                **{
                    'max_' + k: max(r[k] for r in part)
                    for k in ('gap_bias', 'gap_rmse', 'eval_bias', 'eval_rmse')
                },
                worst=max(part, key=lambda r: r['gap_rmse'])['omitted']
            )


def external_summary(data, methods=None):
    if methods is None:
        (group_method,) = {r['method'] for r in data if r['method'] in ('inventory', 'compact', 'adaptive')}
        methods = ('external_mean', 'blocks', group_method, 'blocks_stop', group_method + '_stop')
    for s in ('fresh', 'confirm', 'pooled'):
        for panel in ['both', *sorted({r['panel'] for r in data})]:
            for group in ('ordinary', 'stops', 24, 36, 48):
                for m in methods:
                    rows = [
                        r
                        for r in data
                        if r['sample'] == s
                        and r['method'] == m
                        and panel in ('both', r['panel'])
                        and (
                            r['stop'] == 'all'
                            if group == 'ordinary'
                            else r['stop'] != 'all' if group == 'stops' else r['stop'] == group
                        )
                    ]
                    if len(rows) != (8 if panel == 'both' else 4) * (3 if group == 'stops' else 1):
                        raise ValueError('Missing external combinations.')
                    yield dict(
                        sample=s,
                        panel=panel,
                        group=group,
                        method=m,
                        **measures(rows),
                        peak=max(r['peak'] for r in rows),
                        boards=fmean(r['boards'] for r in rows),
                        records=fmean(r['records'] for r in rows)
                    )


if __name__ == '__main__':
    import argparse

    from strata48_study import write

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--only', choices=('xmc', 'external'))
    only = parser.parse_args().only
    if only != 'external':
        data = {f: read(f) for f in SIZES}
        write('historical', list(historical()))
        write('historical_gap', list(gap_history()))
        write('summary', [r for f, rows in data.items() for r in summary(rows, f)])
        write('diagnosis', [r for f, rows in data.items() for r in diagnosis(rows, f)])
        refits = list(sensitivity(data['complete'] + data['deletion']))
        write('sensitivity', refits)
        write('gaps', list(gaps(refits)))
        write('budget', list(budgets()))
    if only != 'xmc':
        write('external_summary', list(external_summary(read('external'))))
        write('tight_external_summary', list(external_summary(read('tight_external'))))
        write('adaptive_external_summary', list(external_summary(read('adaptive_external'))))
