"""Inspect XMC interval replays and compute the guard center from a fixed plan."""
import argparse
import json
from pathlib import Path
import sys

from center48 import plan, transfer48
from guard48_method import calculate, PREFIX, SCOPES
from guard48_report import GROUPS, display, read

VIEWS = ('summary', 'diagnosis', 'xmc', 'ordinary', 'rare', 'proposals', 'budget', 'extra', 'historical',
         'ablation', 'calibration')


def report(a):
    view = a.view or 'summary'
    rows = read(view)
    where = dict(method=a.method, panel=a.chip, target=a.target_rmse, stop=a.stop,
                 sample=a.sample, focus=1 if a.focus else None, group=a.group)
    if a.group=='prior22' and view in ('historical','diagnosis','ablation'):
        del where['group']
        where['prior22'] = 1
    if 'sample' in rows[0] and not a.sample and view != 'proposals':
        where['sample'] = 'pooled'
    chosen = [r for r in rows if all(str(r.get(k)) == str(v) for k, v in where.items()
                                     if v is not None)]
    if not chosen:
        raise ValueError('No matching rows.')
    if a.format == 'table' and view == 'summary':
        fields = ('sample','group','method','cells','abs_bias_pp','rmse_pp','width_pp',
                  'coverage_mean','coverage_min','simultaneous_min','over99','both','both_worse')
        return [{k: r[k] for k in fields} for r in chosen]
    if a.format == 'table' and view in ('xmc','ordinary','rare','extra','diagnosis'):
        fields = ('group','panel','target','stop','source','method','trials','narrow_bias',
                  'scale_bias','local_bias','trim_bias','guard_bias','abs_gain_pp','trim_rmse','guard_rmse','both','bias_pp',
                  'coverage_pct','low_pct','simultaneous_low_pct','near','previous_width_pp',
                  'width_pp','wider_pct','rmse_pp')
        return [{k: r[k] for k in fields if k in r} for r in chosen]
    return chosen


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view', choices=VIEWS)
    mode.add_argument('--schedule', action='store_true', help='Generate the initial 48-slot plan.')
    mode.add_argument('--input', help='Read JSON from a file or - for stdin.')
    p.add_argument('--scope', choices=SCOPES,
                   help='Choose a support setting before observing scores. All modes use both historical panels. The default is known.')
    p.add_argument('--method')
    p.add_argument('--group', choices=GROUPS)
    p.add_argument('--focus', action='store_true', help='Show XMC2015 window 02 at 0.2 pp overall in historical, diagnosis or ablation.')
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
        if a.scope and a.input is None:
            raise ValueError('--scope requires --input.')
        if a.schedule or a.input is not None:
            if a.method or a.chip or a.sample or a.group or a.focus:
                raise ValueError('Only the guard rule supports live calculation. Remove filters.')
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
                rows = [calculate(data, a.total, a.target_rmse, int(a.stop), a.scope or 'known')]
        else:
            if any(v is not None for v in (a.total, a.seed, a.addresses)):
                raise ValueError('Use --schedule or --input for live calculations.')
            rows = report(a)
        display.show(rows, a.format, None)
    except (OSError, ValueError, OverflowError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
