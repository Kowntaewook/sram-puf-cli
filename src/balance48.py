"""Consecutive XMC starts and UNO measurements without temperature labels."""
import argparse
import json
from pathlib import Path
import sys

import balance48_method as rule
from balance48_report import display, read
from transfer48 import prefix

VIEWS = ('summary', 'changes', 'xmc', 'ordinary', 'rare', 'proposals', 'budget',
         'uno', 'flags', 'exact', 'rounding')
SHORT = ('panel', 'target', 'stop', 'method', 'group', 'source', 'decimals', 'trials', 'sets',
         'historical_pct', 'baseline_pct', 'coverage_pct', 'low_pct', 'high_pct',
         'near', 'width_pp', 'bias_pp', 'rmse_pp', 'peak', 'records', 'full_pairs')


def report(a):
    rows = read(a.view)
    where = dict(panel=a.chip, method=a.method, target=a.target_rmse, stop=a.stop, sample=a.sample)
    if 'sample' in rows[0] and not a.sample and a.view != 'proposals':
        where['sample'] = 'pooled'
    selected = [r for r in rows if all(str(r.get(k)) == str(v) for k, v in where.items()
                                      if v is not None)]
    if not selected:
        raise ValueError('No matching rows.')
    if a.format == 'table' and a.view not in ('summary', 'proposals', 'budget', 'flags'):
        return [{k: r[k] for k in SHORT if k in r} for r in selected]
    return selected


def live(a):
    if a.chip or a.sample:
        raise ValueError('Panel and sample filters are for reports.')
    if a.schedule and a.seed is None:
        raise ValueError('Set --seed before sampling.')
    if a.input is not None:
        data = json.load(sys.stdin) if a.input == '-' else json.loads(Path(a.input).read_text())
    if a.method == 'complete':
        if any(v is not None for v in (a.stop, a.target_rmse, a.total, a.addresses)):
            raise ValueError('The UNO plan always samples five boards from ten.')
        if a.schedule:
            return rule.complete_plan(a.seed)
        return [dict(method=a.method, boards=5, records=45, **rule.complete(data))]
    if a.method != 'balanced':
        raise ValueError('Choose --method balanced or complete.')
    n = rule.base.prefix(a.total, a.target_rmse)
    if a.schedule:
        # The 160-draw plan is identical for every eventual stop.
        if a.stop is not None:
            raise ValueError('Use --stop only when scoring observations.')
        return prefix('nearby', a.total, a.target_rmse, 24, None, a.seed, a.addresses)
    if a.stop not in ('24', '36', '48'):
        raise ValueError('Supply the observed --stop 24, 36 or 48.')
    result = rule.interval(data, a.total, a.target_rmse, int(a.stop))
    return [dict(method=a.method, audit_boards=n, union_boards=max(n, int(a.stop)),
                 bits=rule.old.SHORT_BITS, **result)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--view', choices=VIEWS)
    mode.add_argument('--schedule', action='store_true')
    mode.add_argument('--input', help='Read JSON from a file or - for stdin.')
    parser.add_argument('--method')
    parser.add_argument('--chip')
    parser.add_argument('--sample', choices=('pooled', 'fresh', 'confirm'))
    parser.add_argument('--target-rmse', type=float, choices=tuple(rule.base.PREFIX))
    parser.add_argument('--stop', choices=('all', 'early', '24', '36', '48'))
    parser.add_argument('--total', type=int)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--addresses', type=int)
    parser.add_argument('--format', choices=('json', 'csv', 'table'), default='table')
    a = parser.parse_args()
    try:
        if a.schedule or a.input is not None:
            if not a.schedule and (a.seed is not None or a.addresses is not None):
                raise ValueError('Seed and address count belong to --schedule.')
            rows = live(a)
        else:
            if any(v is not None for v in (a.total, a.seed, a.addresses)):
                raise ValueError('Use --input or --schedule for a live calculation.')
            a.view = a.view or 'summary'
            rows = report(a)
        display.show(rows, a.format, None)
    except (OSError, ValueError, OverflowError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
