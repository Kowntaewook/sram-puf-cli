"""Report the paired XMC replay and sensitivity to chip composition."""

from functools import cache
from statistics import fmean

import shift48_report as prior
import strata48_report as old
from response48_external import CHANGES, HELD, NEW
from response48_method import METHODS, OUT
from strata48_report import SIZES, by_cell, counts, key
from variance48_report import variance

display = old.display
ALL = ('variance', *METHODS)
EXTERNAL = (
    'external_mean',
    'blocks',
    'adaptive',
    'blocks_stop',
    'adaptive_stop',
    'partial',
    'tilt_free',
    'constant',
    'response',
)


STABLE = (*EXTERNAL, 'early_only', 'stable')


def read(name):
    return old.load_csv(name, OUT)


@cache
def groups():
    full = [r for r in prior.read('diagnosis') if r['family'] == 'complete']
    losses = {key(r) for r in full if max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0}
    wins = {key(r) for r in full if min(r['abs_gain_pp'], r['rmse_gain_pp']) > 0}
    if (len(losses), len(wins), len(full)) != (2, 104, 176):
        raise ValueError('Previous comparison changed.')
    return dict(loss2=losses, prior104=wins, **prior.groups())


def decompose(rows, family, methods=METHODS):
    return prior.decompose(rows, family, methods)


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
                wins, losses = counts(block, m, 'shift')
                a, b = counts(block, m, 'variance')
                yield dict(
                    sample=sample,
                    family=family,
                    group=group,
                    method=m,
                    **old.measures([v[m] for v in block]),
                    both=wins,
                    both_worse=losses,
                    vs_variance_wins=a,
                    vs_variance_losses=b,
                    variance=fmean(variance(v[m]) for v in block),
                    lower_variance=sum(variance(v[m]) < variance(v['shift']) for v in block),
                )


def stop_summary(data):
    rows = [r for block in data.values() for r in block if r['sample'] == 'pooled']
    for k in (24, 36, 48):
        for m in ALL:
            exact = [r for r in rows if r['method'] == m and r['stop'] == k]
            if len(exact) != 888:
                raise ValueError('Missing stop cells.')
            yield dict(stop=k, method=m, **old.measures(exact))


def external_summary(rows, stable=False):
    for name in (*CHANGES, *NEW) if stable else CHANGES:
        part = [r for r in rows if r['change'] == name]
        for r in old.external_summary(part, STABLE if stable else EXTERNAL):
            yield dict(change=name, **r)


def external_cells(rows, sample='pooled'):
    bank = {}
    for r in rows:
        if r['sample'] == sample:
            block = bank.setdefault((r['change'], *key(r)), {})
            if r['method'] in block:
                raise ValueError('Duplicate external result.')
            block[r['method']] = r
    return bank


@cache
def historical_groups():
    bank = external_cells(prior.read('ablation'))
    tags = {}
    for k, block in bank.items():
        if k[-1] == 'all':
            continue
        win, loss = counts([block], 'tilt_free', 'partial')
        tags[k] = 'loss19' if loss else 'prior111' if win else 'mixed'
    if [list(tags.values()).count(label) for label in ('loss19', 'prior111', 'mixed')] != [19, 111, 62]:
        raise ValueError('Historical composition groups changed.')
    return tags


def diagnose(rows, ref, method):
    tags = historical_groups()
    for k, block in external_cells(rows).items():
        name, p, t, stop = k
        a, b = block[ref], block[method]
        yield {
            'change': name,
            'panel': p,
            'target': t,
            'stop': stop,
            'group': (
                'ordinary' if stop == 'all' else 'held' if name in HELD else 'new' if name in NEW else tags[k]
            ),
            'reference': ref,
            'method': method,
            'previous_bias': a['bias_pp'],
            'bias_pp': b['bias_pp'],
            'previous_rmse': a['rmse_pp'],
            'rmse_pp': b['rmse_pp'],
            'abs_gain_pp': abs(a['bias_pp']) - abs(b['bias_pp']),
            'rmse_gain_pp': a['rmse_pp'] - b['rmse_pp'],
            'bias_square_change': b['bias_pp'] ** 2 - a['bias_pp'] ** 2,
            'variance_change': variance(b) - variance(a),
        }


def aggregate(rows, stable=False):
    methods = STABLE if stable else EXTERNAL
    cohorts = {'known': tuple(name for name in CHANGES if name not in HELD), 'held': HELD}
    if stable:
        cohorts['new'] = NEW
    labels = historical_groups()
    for sample in ('fresh', 'confirm', 'pooled'):
        bank = external_cells(rows, sample)
        if {k[0] for k in bank} != {name for names in cohorts.values() for name in names}:
            raise ValueError('Unexpected composition.')
        for cohort, names in cohorts.items():
            ordinary = [(k, v) for k, v in bank.items() if k[0] in names and k[-1] == 'all']
            exact = [(k, v) for k, v in bank.items() if k[0] in names and k[-1] != 'all']
            n = 8 * len(names)
            if (
                len(ordinary) != n
                or len(exact) != n * 3
                or any(set(v) != set(methods) for _, v in ordinary + exact)
            ):
                raise ValueError('Incomplete composition checks.')
            sets = {'ordinary': [v for _, v in ordinary], 'stops': [v for _, v in exact]}
            for stop in (24, 36, 48):
                sets[stop] = [v for k, v in exact if k[-1] == stop]
            if cohort == 'known':
                for name in ('loss19', 'prior111', 'mixed'):
                    sets[name] = [v for k, v in exact if labels[k] == name]
            for group, block in sets.items():
                for m in methods[5:]:
                    wins, losses = counts(block, m, 'tilt_free')
                    a, b = counts(block, m, 'partial')
                    yield dict(
                        sample=sample,
                        cohort=cohort,
                        group=group,
                        method=m,
                        **old.measures([v[m] for v in block]),
                        both=wins,
                        both_worse=losses,
                        vs_partial_wins=a,
                        vs_partial_losses=b,
                    )


def build(only=None):
    from response48_study import write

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
    if only in (None, 'external'):
        rows = read('external')
        write('external_history', list(diagnose(prior.read('ablation'), 'partial', 'tilt_free')))
        write('external_diagnosis', list(diagnose(rows, 'tilt_free', 'response')))
        write('external_summary', list(external_summary(rows)))
        write('aggregate', list(aggregate(rows)))
    if only in (None, 'stable'):
        rows = read('stable')
        write('stable_diagnosis', list(diagnose(rows, 'tilt_free', 'stable')))
        write('stable_summary', list(external_summary(rows, True)))
        write('stable_aggregate', list(aggregate(rows, True)))


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument('--only', choices=('xmc', 'external', 'stable'))
    build(parser.parse_args().only)
