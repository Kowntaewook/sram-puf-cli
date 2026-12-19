"""Paired variance decomposition and comparisons by actual stopping count."""

from functools import cache
from statistics import fmean

import strata48_report as old
from strata48_report import SIZES, by_cell, counts, key
from variance48_method import METHODS, OUT

display = old.display
ALL = ('refined', *METHODS)
EXTERNAL = (
    'external_mean',
    'blocks',
    'adaptive',
    'shape',
    'bands',
    'blocks_stop',
    'adaptive_stop',
    'shape_stop',
    'bands_stop',
)


def read(name):
    return old.load_csv(name, OUT)


@cache
def groups():
    prior = old.groups()
    full = [r for r in old.read('diagnosis') if r['family'] == 'complete']
    losses = {key(r) for r in full if max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0}
    wins = {key(r) for r in full if min(r['abs_gain_pp'], r['rmse_gain_pp']) > 0}
    if len(losses) != 11 or len(wins) != 109 or len(full) != 176:
        raise ValueError('Previous comparison changed.')
    return dict(
        total=prior['total'],
        loss11=losses,
        prior109=wins,
        window11={k for k in prior['total'] if k[0] == 'XMC2015_block_11'},
        **{k: prior[k] for k in ('loss2015', 'loss2016', 'core128', 'XMC2015', 'XMC2016')},
    )


def variance(r):
    return r['rmse_pp'] ** 2 - r['bias_pp'] ** 2


def decompose(rows, family, methods=METHODS):
    # The reference stores E[(challenger - reference)^2] from the same draws.
    bank = by_cell(rows, 'pooled')
    for r in old.diagnosis(rows, family, methods):
        block = bank[r['omitted'], *key(r)]
        a, b = (block[m] for m in methods)
        increment = a['diff_second'] - (b['bias_pp'] - a['bias_pp']) ** 2
        change = variance(b) - variance(a)
        yield dict(
            r,
            bias_square_change=b['bias_pp'] ** 2 - a['bias_pp'] ** 2,
            variance_change=change,
            increment_variance=increment,
            twice_covariance=change - increment,
            previous_variance=variance(a),
            variance=variance(b),
        )


def summary(rows, family):
    for sample in ('fresh', 'confirm', 'pooled'):
        bank = by_cell(rows, sample)
        if len(bank) != SIZES[family] or any(set(v) != set(ALL) for v in bank.values()):
            raise ValueError('Incomplete paired comparison.')
        sets = {'total': list(bank.values())}
        if family in ('complete', 'deletion'):
            sets.update({g: [v for k, v in bank.items() if k[1:] in ks] for g, ks in groups().items()})
        else:
            sets['initial'] = [v for k, v in bank.items() if k[1][8:] == 'block_01']
        for group, block in sets.items():
            for m in ALL:
                wins, losses = counts(block, m, 'strata')
                a, b = counts(block, m, 'refined')
                yield dict(
                    sample=sample,
                    family=family,
                    group=group,
                    method=m,
                    **old.measures([v[m] for v in block]),
                    both=wins,
                    both_worse=losses,
                    vs_refined_wins=a,
                    vs_refined_losses=b,
                    variance=fmean(variance(v[m]) for v in block),
                    lower_variance=sum(variance(v[m]) < variance(v['strata']) for v in block),
                )


def stop_summary(data):
    rows = [r for block in data.values() for r in block if r['sample'] == 'pooled']
    for k in (24, 36, 48):
        for m in ALL:
            exact = [r for r in rows if r['method'] == m and r['stop'] == k]
            if len(exact) != 888:
                raise ValueError('Missing stop cells.')
            yield dict(stop=k, method=m, **old.measures(exact))


def mixture_summary(rows):
    for name in ('original', 'thin_low', 'thin_high'):
        part = [r for r in rows if r['change'] == name]
        for r in old.external_summary(part, (*EXTERNAL, 'partial', 'partial_stop')):
            yield dict(change=name, **r)


def build(only=None):
    from variance48_study import write

    if only in (None, 'xmc'):
        data = {f: read(f) for f in SIZES}
        write(
            'historical',
            [r for f in ('complete', 'deletion') for r in decompose(old.read(f), f, old.METHODS)],
        )
        write('summary', [r for f, rows in data.items() for r in summary(rows, f)])
        write('diagnosis', [r for f, rows in data.items() for r in decompose(rows, f)])
        write('stops', list(stop_summary(data)))
        refits = list(old.sensitivity(data['complete'] + data['deletion'], read('training'), ALL))
        write('sensitivity', refits)
        write('gaps', list(old.gaps(refits, ALL)))
        write('budget', list(old.budgets(read('cost'))))
    if only in (None, 'external'):
        write('external_summary', list(old.external_summary(read('external'), EXTERNAL)))
    if only in (None, 'mixture'):
        write('mixture_summary', list(mixture_summary(read('mixture'))))


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument('--only', choices=('xmc', 'external', 'mixture'))
    build(parser.parse_args().only)
