"""Offline CLI for the 48-board audit experiment."""
import argparse
import csv
import json
from pathlib import Path
import sys

import portable48_budget as budget
import portable48_lean as lean
import portable48_method as base
import portable48_rules as rules
import taltech

VIEWS = ('summary','diagnosis','distribution','screen','selection','coverage','cost',
         'rare_coverage','rare_cost','external','followup_coverage','followup_cost',
         'replay_coverage','replay_cost','small','levels','check','check_cost','check_small',
         'lean','lean_cost')
SHORT = ('panel','target','method','stop','trials','coverage_pct','low_pct','high_pct','near',
         'all_pct','early_pct','all_pass','early_pass','width_pp','rmse_pp','audit_rmse_pp',
         'added','cost','unit','peak','records','cycles')


def parse(x):
    try:
        return json.loads(x) if x else None
    except ValueError:
        return x


def table(a):
    rows = [{k:parse(v) for k,v in row.items()} for row in taltech.read_csv(base.OUT/(a.view+'.csv'))]
    filters = dict(sample=a.sample,method=a.method,panel=a.chip,target=a.target_rmse,stop=a.stop)
    if 'sample' not in rows[0]:
        del filters['sample']
    if a.view=='summary' and not a.method:
        filters['primary'] = 1
    if a.policy:
        if a.view not in ('check','check_cost'):
            raise ValueError('In report mode --policy is available for check and check_cost.')
        filters[a.policy] = 1
    rows = [row for row in rows if all(str(row.get(k))==str(v) for k,v in filters.items() if v is not None)]
    if not rows:
        raise ValueError('No matching rows.')
    return rows


def compute(a):
    if not a.total or a.total<2:
        raise ValueError('Specify the finite frame size with --total.')
    name = a.method
    if name and (a.policy or a.calendar):
        raise ValueError('Use either an explicit method or a policy.')
    if not name:
        if a.policy in ('budget','lean'):
            chooser = budget.choose if a.policy=='budget' else lean.select
            name = chooser(a.total,a.target_rmse,a.calendar)
        else:
            name = rules.route(a.total,a.calendar)
    if a.schedule:
        if a.seed is None:
            raise ValueError('Set --seed before making any measurements.')
        if name in ('economy','reuse'):
            if not a.addresses:
                raise ValueError('Set --addresses to the number of bit indices.')
            iterator = base.bit_plan(a.total,24,48,a.addresses,a.seed,3 if name=='reuse' else 9)
        elif name=='stratified4':
            iterator = base.schedule(a.total,4,a.seed)
        elif name in ('by_pair2','by_pair3','by_pair4'):
            iterator = budget.by_pair_plan(a.total,int(name[-1]),a.seed)
        else:
            iterator = rules.plan(name,a.total,a.seed,a.addresses)
        return [dict(method=name,**r) for r in iterator]
    data = json.loads(sys.stdin.read() if a.scores=='-' else Path(a.scores).read_text(encoding='utf8'))
    if name in ('economy','reuse'):
        result = base.bit_interval(data,a.total,24,48)
    elif name in ('by_pair2','by_pair3','by_pair4'):
        result = budget.by_pair_interval(data,a.total,int(name[-1]))
    elif name=='stratified4':
        result = base.stratified(data,a.total,4)
    else:
        result = rules.estimate(name,a.total,data)
    return [dict(method=name,total=a.total,**result)]


def show(rows,fmt,view):
    if fmt=='json':
        print(json.dumps(rows,ensure_ascii=False,allow_nan=False))
    elif fmt=='csv':
        writer = csv.DictWriter(sys.stdout,list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    else:
        keys = list(rows[0])
        if view and view not in ('diagnosis','distribution','selection','screen','levels'):
            keys = [k for k in SHORT if k in rows[0]]
        def format_cell(v):
            if isinstance(v,float):
                return f'{v:.5f}'.rstrip('0').rstrip('.')
            return '-' if v is None else str(v)
        items = [keys]+[[format_cell(r[k]) for k in keys] for r in rows]
        widths = [max(map(len,col)) for col in zip(*items)]
        for row in items:
            print('  '.join(x.ljust(w) for x,w in zip(row,widths)).rstrip())


def main():
    p = argparse.ArgumentParser(description='Inspect coverage, plan an audit or compute one interval.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=VIEWS)
    mode.add_argument('--schedule',action='store_true',help='Generate a plan before collecting observations.')
    mode.add_argument('--scores',help='Read audit data from a JSON file or - for stdin.')
    p.add_argument('--total',type=int,help='Number of boards in the finite frame.')
    p.add_argument('--addresses',type=int,help='Number of usable bits per board, indexed from zero.')
    p.add_argument('--seed',type=int)
    p.add_argument('--calendar',action='store_true',help='Use the prepaid 84-board calendar protocol.')
    p.add_argument('--policy',choices=('primary','budget','lean'))
    p.add_argument('--method')
    p.add_argument('--chip')
    p.add_argument('--target-rmse',type=float,choices=(.5,.4,.3,.2))
    p.add_argument('--stop',choices=('early','all','24','36','48'))
    p.add_argument('--sample',choices=('pooled','fresh','confirm'),default='pooled')
    p.add_argument('--format',choices=('table','json','csv'),default='table')
    a = p.parse_args()
    try:
        if a.schedule or a.scores:
            if a.chip or a.stop:
                raise ValueError('Chip and stop filters are only valid in report mode.')
            rows = compute(a)
        else:
            if a.total is not None or a.addresses is not None or a.seed is not None or a.calendar:
                raise ValueError('Choose --scores or --schedule for a live audit.')
            if not a.view:
                a.view = 'check'
                a.stop = a.stop or 'early'
                if not a.method:
                    a.policy = a.policy or 'primary'
            rows = table(a)
        show(rows,a.format,a.view)
    except (OSError,ValueError,OverflowError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()
