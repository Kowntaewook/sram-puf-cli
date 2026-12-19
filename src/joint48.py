"""Compare XMC and external estimates by actual stopping count."""

import argparse
import json
import sys
from pathlib import Path

import joint48_external
from center48 import plan, transfer48
from joint48_method import PANELS, PREFIX, calculate, models
from joint48_report import display, groups, key, labels, loss6, read

VIEWS = (
    'summary',
    'diagnosis',
    'complete',
    'deletion',
    'holdout',
    'supplement',
    'training',
    'gaps',
    'sensitivity',
    'historical',
    'stops',
    'half',
    'scaling',
    'external',
    'external_summary',
    'external_proposals',
    'external_history',
    'external_diagnosis',
    'aggregate',
    'budget',
    'cost',
    'proposals',
)


def report(a):
    view = a.view or 'summary'
    if a.scaled and (view.startswith('external') or view in ('aggregate', 'historical', 'half', 'scaling')):
        raise ValueError('Use --scaled only for the second XMC replay.')
    rows = read(view, a.scaled)
    where = {
        'change': a.change,
        'cohort': a.cohort,
        'reference': a.reference,
        'method': a.method,
        'panel': a.chip,
        'target': a.target_rmse,
        'stop': a.stop,
        'sample': a.sample,
        'group': a.group,
        'omitted': a.omit,
        'training': a.source,
        'family': a.family,
    }
    if 'sample' in rows[0] and not a.sample and view not in ('proposals', 'cost', 'external_proposals'):
        where['sample'] = 'pooled'
    if view in ('summary', 'diagnosis') and not a.family:
        where['family'] = 'complete'
    if view == 'summary' and not a.group:
        where['group'] = 'total'
    if view == 'external_summary' and not a.chip:
        where['panel'] = 'both'
    if view in ('deletion', 'complete', 'diagnosis', 'historical', 'training') and a.group:
        keys = loss6() if a.group == 'loss6' and a.scaled else groups().get(a.group, set())
        rows = [r for r in rows if key(r) in keys]
        del where['group']
    if view in ('external_diagnosis', 'external_history') and a.group in labels():
        keys = labels()[a.group]
        rows = [r for r in rows if (r['change'], *key(r)) in keys]
        del where['group']
    chosen = [r for r in rows if all(str(r.get(k)) == str(v) for k, v in where.items() if v is not None)]
    if not chosen:
        raise ValueError('No matching rows.')
    if a.format == 'table' and view == 'external':
        fields = (
            'change',
            'panel',
            'target',
            'stop',
            'trials',
            'method',
            'bias_pp',
            'rmse_pp',
            'coverage_pct',
            'simultaneous_low_pct',
            'width_pp',
            'peak',
        )
        return [{k: r[k] for k in fields if k in r} for r in chosen]
    if a.format == 'table' and view in (
        'summary',
        'stops',
        'aggregate',
        'external_summary',
    ):
        fields = (
            'change',
            'cohort',
            'group',
            'stop',
            'method',
            'cells',
            'abs_bias_pp',
            'rmse_pp',
            'width_pp',
            'coverage_min',
            'simultaneous_min',
            'observed95',
            'both',
            'both_worse',
            'vs_partial_losses',
            'vs_tilt_losses',
            'variance',
            'lower_variance',
        )
        return [{k: r[k] for k in fields if k in r} for r in chosen]
    return chosen


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view', choices=VIEWS)
    mode.add_argument('--schedule', action='store_true', help='Generate the initial 48-slot plan.')
    mode.add_argument('--input', help='Read JSON from a file or - for stdin.')
    p.add_argument(
        '--scope', choices=('xmc', 'external'), help='Choose before data collection. Required with --input.'
    )
    p.add_argument(
        '--source', choices=PANELS, help='Source for XMC candidates. Shared calibration uses both years.'
    )
    p.add_argument(
        '--omit', choices=tuple(models()[PANELS[0]]), help='Omit a window only from the two candidates.'
    )
    p.add_argument(
        '--scaled', action='store_true', help='Use the second XMC replay and its fixed 40% increment.'
    )
    p.add_argument(
        '--reference',
        choices=('partial', 'tilt_free', 'stable'),
        help='Filter external diagnoses by comparator.',
    )
    p.add_argument(
        '--cohort', choices=tuple(joint48_external.COHORTS), help='Filter the aggregate comparison.'
    )
    p.add_argument(
        '--change',
        choices=joint48_external.CHANGES,
        help='Filter composition tables.',
    )
    p.add_argument(
        '--estimator',
        choices=joint48_external.CHOICES,
        help='External live estimator chosen before measuring. Only partial uses historical proportions directly.',
    )
    p.add_argument('--method')
    p.add_argument(
        '--family',
        choices=('complete', 'deletion', 'holdout', 'supplement'),
        help='Family for summary or diagnosis.',
    )
    p.add_argument(
        '--group',
        metavar='GROUP',
        help='Examples include total, loss3, prior95, loss25, loss15, ordinary, stops and 24.',
    )
    p.add_argument('--chip')
    p.add_argument('--sample', choices=('pooled', 'fresh', 'confirm'))
    p.add_argument('--target-rmse', type=float, choices=tuple(PREFIX))
    p.add_argument('--stop', choices=('all', 'early', '24', '36', '48'))
    p.add_argument('--total', type=int)
    p.add_argument('--seed', type=int)
    p.add_argument('--addresses', type=int, help='With --schedule, output the bit plan instead.')
    p.add_argument('--format', choices=('json', 'csv', 'table'), default='table')
    a = p.parse_args()
    try:
        if a.scaled and (a.scope == 'external' or a.schedule):
            raise ValueError('Use --scaled for XMC results or XMC input only.')
        if a.estimator and (a.input is None or a.scope != 'external'):
            raise ValueError('Use --estimator with external input only.')
        if a.scope and a.input is None:
            raise ValueError('Use --scope with --input only.')
        if a.schedule and (a.source or a.omit):
            raise ValueError('Training choices apply to reports or --input only.')
        if a.schedule or a.input is not None:
            if a.cohort or a.reference or a.change or a.method or a.chip or a.sample or a.group or a.family:
                raise ValueError('Remove report filters during live calculation.')
            if a.schedule:
                if a.seed is None or a.stop is not None:
                    raise ValueError('Supply a seed before measurement and omit the stop.')
                if a.addresses is None:
                    rows = plan(a.total, a.target_rmse, a.seed)
                else:
                    rows = transfer48.prefix('nearby', a.total, a.target_rmse, 24, None, a.seed, a.addresses)
            else:
                if a.seed is not None or a.addresses is not None or a.stop not in ('24', '36', '48'):
                    raise ValueError('Supply the actual stop and recorded assignments, without a new seed.')
                if not a.scope:
                    raise ValueError('Supply --scope xmc or --scope external.')
                data = json.load(sys.stdin) if a.input == '-' else json.loads(Path(a.input).read_text())
                params = data, a.total, a.target_rmse, int(a.stop)
                if a.scope == 'external':
                    if a.source or a.omit:
                        raise ValueError('External estimates use neither a source nor an omission.')
                    if not a.estimator:
                        raise ValueError('Select --estimator before measuring.')
                    result = joint48_external.calculate(*params, method=a.estimator)
                    result['scope_note'] = {
                        'partial': 'Internal mixture check only. Historical score frequencies required.',
                        'tilt_free': 'Internal check on known chips. Fitted on three compositions.',
                        'response': 'Internal check on known chips. Fitted on eight compositions.',
                        'joint': 'Internal comparison on known chips. Calibration uses eight compositions.',
                        'stable': 'Residual fitted on eight known compositions. No independent chip validation.',
                    }[a.estimator]
                    if a.estimator != 'partial':
                        result['scope_note'] += ' The estimate can extrapolate beyond the sample range.'
                    rows = [result]
                else:
                    rows = [calculate(*params, a.source, a.omit or 'none', scaled=a.scaled)]
        else:
            if any(v is not None for v in (a.total, a.seed, a.addresses)):
                raise ValueError('Use --schedule or --input for live calculations.')
            rows = report(a)
        display.show(rows, a.format, None)
    except (OSError, ValueError, OverflowError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
