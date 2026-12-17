"""Inspect XMC interval replays and compute the adjusted center from a fixed plan."""
import argparse
import json
from pathlib import Path
import sys

from center48 import plan, transfer48
from tail48_method import calculate, PREFIX
from tail48_report import display, read

VIEWS = ('summary', 'diagnosis', 'xmc', 'ordinary', 'rare', 'proposals', 'budget', 'extra', 'levels')
GROUPS = ('focus17','other55','stops','24','36','48','all','early','miss10','other46','extra')


def report(a):
    view = a.view or 'summary'
    rows = read(view)
    where = dict(method=a.method, panel=a.chip, target=a.target_rmse, stop=a.stop,
                 sample=a.sample, focus=1 if a.focus else None, group=a.group)
    if 'sample' in rows[0] and not a.sample and view != 'proposals':
        where['sample'] = 'pooled'
    chosen = [r for r in rows if all(str(r.get(k)) == str(v) for k, v in where.items()
                                     if v is not None)]
    if not chosen:
        raise ValueError('No matching rows.')
    if a.format == 'table' and view in ('xmc','ordinary','rare','extra','diagnosis'):
        fields = ('group','panel','target','focus','stop','source','method','trials','balanced_bias',
                  'weighted_bias','adjusted_bias','abs_gain_pp','gain_lower_pp','bias_pp',
                  'weighted_coverage','coverage_pct','low_pct',
                  'high_pct','near','width_pp','rmse_pp')
        return [{k: r[k] for k in fields if k in r} for r in chosen]
    return chosen


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view', choices=VIEWS)
    mode.add_argument('--schedule', action='store_true', help='Generate the initial 48-slot plan.')
    mode.add_argument('--input', help='Read JSON from a file or - for stdin.')
    p.add_argument('--method')
    p.add_argument('--group', choices=GROUPS)
    p.add_argument('--focus', action='store_true', help='Show the original 17 and 10 cells in diagnosis.')
    p.add_argument('--chip')
    p.add_argument('--sample', choices=('pooled','fresh','confirm'))
    p.add_argument('--target-rmse', type=float, choices=tuple(PREFIX))
    p.add_argument('--stop', choices=('all','early','24','36','48'))
    p.add_argument('--total', type=int)
    p.add_argument('--seed', type=int)
    p.add_argument('--addresses', type=int, help='With --schedule, output the bit plan instead.')
    p.add_argument('--format', choices=('json','csv','table'), default='table')
    a = p.parse_args()
    try:
        if a.schedule or a.input is not None:
            if a.method or a.chip or a.sample or a.group or a.focus:
                raise ValueError('Only the adjusted rule supports live calculation. Remove filters.')
            if a.schedule:
                if a.seed is None or a.stop is not None:
                    raise ValueError('Supply a seed before measurement and omit the stop.')
                if a.addresses is None:
                    rows = plan(a.total, a.target_rmse, a.seed)
                else:
                    rows = transfer48.prefix('nearby', a.total, a.target_rmse, 24,
                                             None, a.seed, a.addresses)
            else:
                if a.seed is not None or a.addresses is not None or a.stop not in ('24','36','48'):
                    raise ValueError('Supply the actual stop and recorded assignments, without a new seed.')
                data = json.load(sys.stdin) if a.input == '-' else json.loads(Path(a.input).read_text())
                rows = [calculate(data, a.total, a.target_rmse, int(a.stop))]
        else:
            if any(v is not None for v in (a.total, a.seed, a.addresses)):
                raise ValueError('Use --schedule or --input for live calculations.')
            rows = report(a)
        display.show(rows, a.format, None)
    except (OSError, ValueError, OverflowError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
