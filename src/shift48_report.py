"""Report the paired XMC replay and sensitivity to chip composition."""

from functools import cache
from statistics import fmean

import strata48_report as old
import variance48_report as prior
from shift48_external import CHANGES, FOLLOW
from shift48_method import METHODS, OUT
from strata48_report import SIZES, by_cell, counts, key

display = old.display
ALL = ('strata', *METHODS)
EXTERNAL = (
    'external_mean',
    'blocks',
    'adaptive',
    'blocks_stop',
    'adaptive_stop',
    'partial',
    'partial_stop',
    'mix',
)


def read(name):
    return old.load_csv(name, OUT)


@cache
def groups():
    full = [r for r in prior.read('diagnosis') if r['family'] == 'complete']
    losses = {key(r) for r in full if max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0}
    wins = {key(r) for r in full if min(r['abs_gain_pp'], r['rmse_gain_pp']) > 0}
    if (len(losses), len(wins), len(full)) != (8, 94, 176):
        raise ValueError('Previous comparison changed.')
    return dict(loss8=losses, prior94=wins, **prior.groups())


def decompose(rows, family, methods=METHODS):
    return prior.decompose(rows, family, methods)


def composition_bias():
    """Reconstruct signed bias components from the previous paired simulations."""
    bank = {}
    for r in prior.read('mixture'):
        if r['sample'] == 'pooled':
            bank.setdefault((r['change'], *key(r)), {})[r['method']] = r
    for (name, p, t, k), block in bank.items():
        mean = block['external_mean']['bias_pp']
        permutation = 0.15 * (block['blocks']['bias_pp'] - mean)
        bias = block['partial']['bias_pp']
        yield {
            'change': name,
            'panel': p,
            'target': t,
            'stop': k,
            'kind': block['partial']['kind'],
            'reserved_pp': mean,
            'permutation_pp': permutation,
            'frequencies_pp': bias - mean - permutation,
            'bias_pp': bias,
        }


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
                wins, losses = counts(block, m, 'variance')
                a, b = counts(block, m, 'strata')
                yield dict(
                    sample=sample,
                    family=family,
                    group=group,
                    method=m,
                    **old.measures([v[m] for v in block]),
                    both=wins,
                    both_worse=losses,
                    vs_strata_wins=a,
                    vs_strata_losses=b,
                    variance=fmean(prior.variance(v[m]) for v in block),
                    lower_variance=sum(prior.variance(v[m]) < prior.variance(v['variance']) for v in block),
                )


def stop_summary(data):
    rows = [r for block in data.values() for r in block if r['sample'] == 'pooled']
    for k in (24, 36, 48):
        for m in ALL:
            exact = [r for r in rows if r['method'] == m and r['stop'] == k]
            if len(exact) != 888:
                raise ValueError('Missing stop cells.')
            yield dict(stop=k, method=m, **old.measures(exact))


def mixture_summary(rows, follow=False, free=False):
    follow = follow or free
    methods = (*EXTERNAL, 'tilt') if follow else EXTERNAL
    if free:
        methods += ('mix_free', 'tilt_free')
    for name in FOLLOW if follow else CHANGES:
        part = [r for r in rows if r['change'] == name]
        for r in old.external_summary(part, methods):
            yield dict(change=name, **r)


def aggregate(rows):
    for sample in ('fresh', 'confirm', 'pooled'):
        for group in ('ordinary', 'stops', 24, 36, 48):
            for m in ('partial', 'mix', 'tilt', 'mix_free', 'tilt_free'):
                part = [
                    r
                    for r in rows
                    if r['sample'] == sample
                    and r['method'] == m
                    and (
                        r['stop'] == 'all'
                        if group == 'ordinary'
                        else r['stop'] != 'all' if group == 'stops' else r['stop'] == group
                    )
                ]
                if len(part) != (192 if group == 'stops' else 64):
                    raise ValueError('Incomplete composition checks.')
                yield dict(sample=sample, group=group, method=m, **old.measures(part))


def build(only=None):
    from shift48_study import write

    if only in (None, 'xmc'):
        data = {f: read(f) for f in SIZES}
        write(
            'historical',
            [r for f in ('complete', 'deletion') for r in decompose(prior.read(f), f, prior.METHODS)],
        )
        write('summary', [r for f, rows in data.items() for r in summary(rows, f)])
        write('diagnosis', [r for f, rows in data.items() for r in decompose(rows, f)])
        write('stops', list(stop_summary(data)))
        refits = list(old.sensitivity(data['complete'] + data['deletion'], read('training'), ALL))
        write('sensitivity', refits)
        write('gaps', list(old.gaps(refits, ALL)))
        write('budget', list(old.budgets(read('cost'))))
    if only in (None, 'mixture'):
        write('composition_bias', list(composition_bias()))
        write('mixture_summary', list(mixture_summary(read('mixture'))))

    if only in (None, 'followup'):
        write('followup_summary', list(mixture_summary(read('followup'), True)))

    if only in (None, 'ablation'):
        rows = read('ablation')
        write('ablation_summary', list(mixture_summary(rows, free=True)))
        write('aggregate', list(aggregate(rows)))


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument('--only', choices=('xmc', 'mixture', 'followup', 'ablation'))
    build(parser.parse_args().only)
