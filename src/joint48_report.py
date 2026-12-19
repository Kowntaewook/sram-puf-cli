"""Report the paired XMC replay and sensitivity to chip composition."""

from functools import cache
from statistics import fmean

import response48_report as prior
import strata48_report as old
from joint48_external import CHANGES, COHORTS
from joint48_method import METHODS, OUT
from strata48_report import SIZES, by_cell, counts, key
from variance48_report import variance

display = old.display
ALL = ('shift', *METHODS)
EXTERNAL = (
    'external_mean',
    'blocks',
    'adaptive',
    'blocks_stop',
    'adaptive_stop',
    'partial',
    'tilt_free',
    'response',
    'stable',
    'simple',
    'joint',
)


def read(name, scaled=False):
    return old.load_csv(name, OUT / 'scaled' if scaled else OUT)


@cache
def groups():
    full = [r for r in prior.read('diagnosis') if r['family'] == 'complete']
    losses = {key(r) for r in full if max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0}
    wins = {key(r) for r in full if min(r['abs_gain_pp'], r['rmse_gain_pp']) > 0}
    if (len(losses), len(wins), len(full)) != (3, 95, 176):
        raise ValueError('Previous comparison changed.')
    return dict(loss3=losses, prior95=wins, **prior.groups())


def decompose(rows, family, methods=METHODS):
    return prior.decompose(rows, family, methods)


@cache
def loss6():
    cells = {
        key(r)
        for r in read('diagnosis')
        if r['family'] == 'complete' and max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0
    }
    if len(cells) != 6:
        raise ValueError('The first comparison changed.')
    return cells


def summary(rows, family, scaled=False):
    for sample in ('fresh', 'confirm', 'pooled'):
        bank = by_cell(rows, sample)
        if len(bank) != SIZES[family] or any(set(v) != set(ALL) for v in bank.values()):
            raise ValueError('Incomplete paired comparison.')
        sets = {'total': list(bank.values())}
        if family in ('complete', 'deletion'):
            sets.update({g: [v for k, v in bank.items() if k[1:] in ks] for g, ks in groups().items()})
            if scaled:
                sets['loss6'] = [v for k, v in bank.items() if k[1:] in loss6()]
        else:
            sets['initial'] = [v for k, v in bank.items() if k[1][8:] == 'block_01']
        for group, block in sets.items():
            for m in ALL:
                wins, losses = counts(block, m, 'response')
                a, b = counts(block, m, 'shift')
                yield dict(
                    sample=sample,
                    family=family,
                    group=group,
                    method=m,
                    **old.measures([v[m] for v in block]),
                    both=wins,
                    both_worse=losses,
                    vs_shift_wins=a,
                    vs_shift_losses=b,
                    variance=fmean(variance(v[m]) for v in block),
                    lower_variance=sum(variance(v[m]) < variance(v['response']) for v in block),
                )


def stop_summary(data):
    rows = [r for block in data.values() for r in block if r['sample'] == 'pooled']
    for k in (24, 36, 48):
        for m in ALL:
            exact = [r for r in rows if r['method'] == m and r['stop'] == k]
            if len(exact) != 888:
                raise ValueError('Missing stop cells.')
            yield dict(stop=k, method=m, **old.measures(exact))


def half_control(rows):
    """Paired historical errors after using half the response increment."""
    for r in rows:
        if r['family'] != 'complete':
            continue
        b = 0.5 * (r['previous_bias'] + r['bias_pp'])
        var = r['previous_variance'] + 0.25 * r['increment_variance'] + 0.5 * r['twice_covariance']
        rmse = (var + b * b) ** 0.5
        yield {
            'panel': r['panel'],
            'target': r['target'],
            'stop': r['stop'],
            'bias_pp': b,
            'rmse_pp': rmse,
            'abs_gain_pp': abs(r['bias_pp']) - abs(b),
            'rmse_gain_pp': r['rmse_pp'] - rmse,
        }


@cache
def labels():
    tags = prior.historical_groups()
    bank = prior.external_cells(prior.read('stable'))
    loss25 = {k for k in tags if counts([bank[k]], 'stable', 'tilt_free')[1]}
    prior75 = {k for k in tags if counts([bank[k]], 'stable', 'tilt_free')[0]}
    loss17 = {k for k in tags if counts([bank[k]], 'stable', 'partial')[1]}
    loss19 = {k for k, v in tags.items() if v == 'loss19'}
    prior111 = {k for k, v in tags.items() if v == 'prior111'}
    items = {
        'loss25': loss25,
        'loss15': loss17 & loss19,
        'loss17': loss17,
        'loss19': loss19,
        'prior111': prior111,
        'prior75': prior75,
    }
    if [len(s) for s in items.values()] != [25, 15, 17, 19, 111, 75] or loss25 & loss17:
        raise ValueError('Previous external comparison changed.')
    return items


def external_history(rows):
    """Use disjoint historical comparison sets. The other two partial losses are separate."""
    for sample in ('fresh', 'confirm', 'pooled'):
        bank = prior.external_cells(rows, sample)
        for k, block in bank.items():
            if k in labels()['loss25']:
                group, ref = 'loss25', 'tilt_free'
            elif k in labels()['loss17']:
                group, ref = ('loss15' if k in labels()['loss15'] else 'other2'), 'partial'
            else:
                continue
            a, b = block[ref], block['stable']
            yield {
                'sample': sample,
                'group': group,
                'change': k[0],
                'panel': k[1],
                'target': k[2],
                'stop': k[3],
                'reference': ref,
                'previous_bias': a['bias_pp'],
                'bias_pp': b['bias_pp'],
                'previous_rmse': a['rmse_pp'],
                'rmse_pp': b['rmse_pp'],
                'abs_gain_pp': abs(a['bias_pp']) - abs(b['bias_pp']),
                'rmse_gain_pp': a['rmse_pp'] - b['rmse_pp'],
                'variance_change': variance(b) - variance(a),
                'bias_square_change': b['bias_pp'] ** 2 - a['bias_pp'] ** 2,
            }


def external_diagnosis(rows):
    for k, block in prior.external_cells(rows).items():
        name, p, t, stop = k
        cohort = next(key for key, changes in COHORTS.items() if name in changes)
        tag = next(
            (g for g in ('loss25', 'loss15') if k in labels()[g]),
            'other2' if k in labels()['loss17'] else 'other',
        )
        for ref in ('stable', 'tilt_free', 'partial'):
            a, b = block[ref], block['joint']
            yield {
                'cohort': cohort,
                'group': tag,
                'change': name,
                'panel': p,
                'target': t,
                'stop': stop,
                'reference': ref,
                'previous_bias': a['bias_pp'],
                'bias_pp': b['bias_pp'],
                'previous_rmse': a['rmse_pp'],
                'rmse_pp': b['rmse_pp'],
                'abs_gain_pp': abs(a['bias_pp']) - abs(b['bias_pp']),
                'rmse_gain_pp': a['rmse_pp'] - b['rmse_pp'],
                'variance_change': variance(b) - variance(a),
                'bias_square_change': b['bias_pp'] ** 2 - a['bias_pp'] ** 2,
            }


def external_summary(rows):
    for name in CHANGES:
        part = [r for r in rows if r['change'] == name]
        for r in old.external_summary(part, EXTERNAL):
            yield dict(change=name, **r)


def aggregate(rows):
    for sample in ('fresh', 'confirm', 'pooled'):
        bank = prior.external_cells(rows, sample)
        if {k[0] for k in bank} != set(CHANGES) or any(set(v) != set(EXTERNAL) for v in bank.values()):
            raise ValueError('Incomplete paired external replay.')
        for cohort, names in COHORTS.items():
            ordinary = [v for k, v in bank.items() if k[0] in names and k[-1] == 'all']
            exact = {k: v for k, v in bank.items() if k[0] in names and k[-1] != 'all'}
            subsets = {'ordinary': ordinary, 'stops': list(exact.values())}
            for stop in (24, 36, 48):
                subsets[stop] = [v for k, v in exact.items() if k[-1] == stop]
            if any(len(subsets[g]) != 8 * len(names) for g in ('ordinary', 24, 36, 48)) or len(
                exact
            ) != 24 * len(names):
                raise ValueError('Incorrect stop counts.')
            if cohort == 'known':
                subsets.update({g: [v for k, v in exact.items() if k in ks] for g, ks in labels().items()})
            for group, block in subsets.items():
                for m in EXTERNAL[5:]:
                    wins, losses = counts(block, m, 'stable')
                    a, b = counts(block, m, 'partial')
                    c, d = counts(block, m, 'tilt_free')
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
                        vs_tilt_wins=c,
                        vs_tilt_losses=d,
                    )


def scaling(rows):
    for weight in (0.25, 0.4, 0.5, 0.6, 0.75, 1.0):
        for group in ('total', 'loss3', 'loss2', 'loss8', 'loss11', 'prior95'):
            deltas = []
            for r in rows:
                if r['family'] != 'complete' or key(r) not in groups()[group]:
                    continue
                b = (1 - weight) * r['previous_bias'] + weight * r['bias_pp']
                var = (
                    r['previous_variance']
                    + weight**2 * r['increment_variance']
                    + weight * r['twice_covariance']
                )
                deltas.append((abs(r['previous_bias']) - abs(b), r['previous_rmse'] - (var + b * b) ** 0.5))
            yield {
                'weight': weight,
                'group': group,
                'cells': len(deltas),
                'both': sum(min(d) > 0 for d in deltas),
                'both_worse': sum(max(d) < 0 for d in deltas),
                'abs_gain_pp': fmean(d[0] for d in deltas),
                'rmse_gain_pp': fmean(d[1] for d in deltas),
            }


def build(only=None):
    from joint48_study import write

    if only in (None, 'xmc'):
        write(
            'historical',
            [r for f in ('complete', 'deletion') for r in decompose(prior.read(f), f, prior.METHODS)],
        )
        write('half', list(half_control(read('historical'))))
    for scaled, mode in ((False, 'xmc'), (True, 'scaled')):
        if only not in (None, mode):
            continue
        data = {f: read(f, scaled) for f in SIZES}
        write('summary', [r for f, rows in data.items() for r in summary(rows, f, scaled)], scaled)
        write('diagnosis', [r for f, rows in data.items() for r in decompose(rows, f)], scaled)
        write('stops', list(stop_summary(data)), scaled)
        refits = list(old.sensitivity(data['complete'] + data['deletion'], read('training', scaled), ALL))
        write('sensitivity', refits, scaled)
        write('gaps', list(old.gaps(refits, ALL)), scaled)
        write('budget', list(old.budgets(read('cost', scaled))), scaled)
        if not scaled:
            write('scaling', list(scaling(read('diagnosis'))))
    if only in (None, 'external'):
        rows = read('external')
        write('external_history', list(external_history(prior.read('stable'))))
        write('external_diagnosis', list(external_diagnosis(rows)))
        write('external_summary', list(external_summary(rows)))
        write('aggregate', list(aggregate(rows)))


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument('--only', choices=('xmc', 'external', 'scaled'))
    build(parser.parse_args().only)
