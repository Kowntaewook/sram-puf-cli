"""Compare XMC residuals or estimate a new panel from a reserved prefix."""
import argparse
import json
from pathlib import Path
import sys

import residual48_refine
from center48 import plan, transfer48
from residual48_method import models, PREFIX, PANELS, calculate
from residual48_report import groups, display, read, key

VIEWS = ('summary','omissions','historical','diagnosis','complete','deletion','sensitivity',
         'temporal','holdout','external','stress','stops','audit','historical_gap','training','budget','cost','proposals')


def report(a):
    view = a.view or 'summary'
    if a.refined and view in ('external','stress','stops','audit','historical','historical_gap'):
        raise ValueError('This view has no second XMC replay.')
    rows = read(view,a.refined)
    where = dict(method=a.method,panel=a.chip,target=a.target_rmse,stop=a.stop,
                 sample=a.sample,group=a.group,omitted=a.omit,training=a.source,family=a.family)
    if 'sample' in rows[0] and not a.sample and view not in ('proposals','cost'):
        where['sample'] = 'pooled'
    if view=='diagnosis' and not a.family:
        where['family'] = 'complete'
    if view in ('deletion','complete','diagnosis','historical','training') and a.group and a.family!='holdout':
        labels = groups().get(a.group,set())
        rows = [r for r in rows if key(r) in labels]
        del where['group']
    if a.source and view in ('summary','omissions','temporal'):
        target, = [p for p in PANELS if p!=a.source]
        if a.group and a.group!=target:
            raise ValueError('Use --source alone to summarize the opposite panel.')
        where['group'] = target
        del where['training']
    chosen = [r for r in rows if all(str(r.get(k))==str(v) for k,v in where.items() if v is not None)]
    if not chosen:
        raise ValueError('No matching rows.')
    if a.format=='table' and view in ('external','stress'):
        fields = ('panel','target','training','method','bias_pp','rmse_pp','coverage_pct','simultaneous_low_pct',
                  'gate_pct','width_pp','peak')
        return [{k:r[k] for k in fields} for r in chosen]
    if a.format=='table' and view in ('summary','omissions','temporal'):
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
    p.add_argument('--refined',action='store_true',help='Use the second XMC replay or its adjusted strength.')
    p.add_argument('--scope',choices=('xmc','external'),help='Choose before data collection. Required with --input.')
    p.add_argument('--source', choices=PANELS,
                   help='Source for XMC candidates. Shared calibration uses both years.')
    p.add_argument('--omit',choices=('any',*models()[PANELS[0]]),
                   help='Omit a window only from the two candidates. Use any for pooled omission reports.')
    p.add_argument('--method')
    p.add_argument('--family',choices=('complete','deletion','holdout'),help='Family for --view diagnosis.')
    p.add_argument('--group', metavar='GROUP',help='Examples include total, loss4, other172 and XMC2015.')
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
        if a.refined and (a.schedule or a.scope=='external'):
            raise ValueError('The follow-up applies to XMC calculation and replay only.')
        if a.scope and a.input is None:
            raise ValueError('Use --scope with --input only.')
        if a.schedule and (a.source or a.omit):
            raise ValueError('Training choices apply to reports or --input only.')
        if a.schedule or a.input is not None:
            if a.method or a.chip or a.sample or a.group or a.family:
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
                if not a.scope:
                    raise ValueError('Supply --scope xmc or --scope external.')
                data = json.load(sys.stdin) if a.input == '-' else json.loads(Path(a.input).read_text())
                params = data,a.total,a.target_rmse,int(a.stop),a.source,a.omit or 'none'
                rows = [residual48_refine.calculate(*params) if a.refined else calculate(*params,scope=a.scope)]
        else:
            if any(v is not None for v in (a.total, a.seed, a.addresses)):
                raise ValueError('Use --schedule or --input for live calculations.')
            rows = report(a)
        display.show(rows, a.format, None)
    except (OSError, ValueError, OverflowError) as exc:
        p.error(str(exc))


if __name__ == '__main__':
    main()
