"""Inspect XMC refits and compute an interval from the original 48-board plan."""
import argparse
import json
from pathlib import Path
import sys

from center48 import plan, transfer48
from resilient48_method import calculate, models, PREFIX, PANELS
from resilient48_report import groups, display, read, key

VIEWS = ('summary','omissions','historical','diagnosis','complete','deletion','sensitivity',
         'cancellation','budget','calibration','proposals','ablation','original')


def report(a):
    view = a.view or 'summary'
    rows = read(view)
    where = dict(method=a.method,panel=a.chip,target=a.target_rmse,stop=a.stop,
                 sample=a.sample,group=a.group,omitted=a.omit,training=a.source)
    if 'sample' in rows[0] and not a.sample and view!='proposals':
        where['sample'] = 'pooled'
    if view in ('deletion','complete','diagnosis','ablation','original') and a.group:
        labels = groups().get(a.group,set())
        rows = [r for r in rows if key(r) in labels]
        del where['group']
    if a.source and view in ('summary','omissions'):
        target, = [p for p in PANELS if p!=a.source]
        if a.group and a.group!=target:
            raise ValueError('Use --source alone to summarize the opposite panel.')
        where['group'] = target
        del where['training']
        rows = [r for r in rows if r['method'] in ('regularized','blend_transfer')]
    if a.source and view in ('deletion','complete'):
        rows = [r for r in rows if not r['panel'].startswith(a.source+'_')
                and r['method'] in ('regularized','blend_transfer')]
        del where['training']
    chosen = [r for r in rows if all(str(r.get(k))==str(v) for k,v in where.items() if v is not None)]
    if not chosen:
        raise ValueError('No matching rows.')
    if a.format=='table' and view in ('summary','omissions'):
        fields = ('group','omitted','method','cells','abs_bias_pp','rmse_pp','width_pp','coverage_min',
                  'simultaneous_min','observed95','both','both_worse')
        return [{k:r[k] for k in fields} for r in chosen]
    return chosen


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view', choices=VIEWS)
    mode.add_argument('--schedule', action='store_true', help='Generate the initial 48-slot plan.')
    mode.add_argument('--input', help='Read JSON from a file or - for stdin.')
    p.add_argument('--source', choices=PANELS,
                   help='Specify the training year for transfer before measurement. Omit for the shared fit.')
    p.add_argument('--omit',choices=('any',*models()[PANELS[0]]),
                   help='Missing training window, such as block_02. Use any for pooled omission reports.')
    p.add_argument('--method')
    p.add_argument('--group', metavar='GROUP',help='Examples include total, transfer11, shared7 and XMC2015.')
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
        if a.schedule and (a.source or a.omit):
            raise ValueError('Training choices apply to reports or --input only.')
        if a.schedule or a.input is not None:
            if a.method or a.chip or a.sample or a.group:
                raise ValueError('Remove report filters during live calculation.')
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
                rows = [calculate(data,a.total,a.target_rmse,int(a.stop),a.source,a.omit or 'none')]
        else:
            if any(v is not None for v in (a.total, a.seed, a.addresses)):
                raise ValueError('Use --schedule or --input for live calculations.')
            rows = report(a)
        display.show(rows, a.format, None)
    except (OSError, ValueError, OverflowError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
