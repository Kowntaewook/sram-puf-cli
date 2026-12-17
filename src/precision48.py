"""Inspect the paired replays and reproduce experimental intervals without NumPy."""
import argparse
import json
from pathlib import Path
import sys

import portable48 as display
import precision48_design as design
import precision48_method as rule

VIEWS = ('xmc','cost','variance','uno','levels','diagnosis','exposure',
         'follow_xmc','follow_cost','follow_uno','repeat')
SHORT = (*display.SHORT,'invalid','exposure','max_records')


def report(a):
    if any(x is not None for x in (a.total,a.addresses,a.seed)):
        raise ValueError('Use --schedule or --scores for a live audit.')
    view = a.view or 'xmc'
    rows = [{k:display.parse(v) for k,v in row.items()}
            for row in display.taltech.read_csv(rule.OUT/(view+'.csv'))]
    filters = dict(method=a.method,sample=a.sample,stop=a.stop,panel=a.chip,target=a.target_rmse)
    if not a.view:
        filters['panel'] = a.chip or 'XMC2016'
        filters['stop'] = a.stop or 'all'
        if not a.method:
            rows = [r for r in rows if r['method'] in ('lean','stable512','fixed46')]
    if 'sample' in rows[0]:
        filters['sample'] = a.sample or 'pooled'
    for key,value in filters.items():
        if value is not None:
            rows = [r for r in rows if str(r.get(key))==str(value)]
    if not rows:
        raise ValueError('No rows match the selected view and filters.')
    if a.format=='table' and view not in ('diagnosis','variance','levels'):
        rows = [{k:r[k] for k in SHORT if k in r} for r in rows]
    return rows


def live(a):
    if a.chip or a.sample:
        raise ValueError('Use --chip and --sample only in report mode.')
    if a.seed is None and (a.schedule or a.method in design.THERMAL):
        raise ValueError('Set --seed before acquisition. Use it again for thermal scoring.')
    if a.scores is not None:
        rows = json.load(sys.stdin) if a.scores=='-' else json.loads(Path(a.scores).read_text())
    if a.method in design.THERMAL:
        if any(x is not None for x in (a.total,a.target_rmse,a.stop,a.addresses)):
            raise ValueError('A temperature sweep uses ten boards, nine sorted levels and no stop.')
        distinct = a.method=='distinct'
        if a.schedule:
            return list((design.distinct_schedule if distinct else rule.thermal_schedule)(a.seed))
        result = (design.distinct_interval if distinct else rule.thermal_interval)(rows,a.seed)
        return [dict(method=a.method,boards=10,**result)]
    if a.method not in design.METHODS:
        raise ValueError('Select stable512, stable40, staged, cold2 or distinct.')
    if a.stop in ('all','early') or (not a.stop and a.method=='staged'):
        raise ValueError('For staged, supply the actual --stop 24, 36 or 48.')
    bits = design.draws(a.method,int(a.stop or 24))
    n = rule.prefix(a.total,a.target_rmse)
    if a.schedule:
        return list(design.schedule(a.total,a.target_rmse,a.seed,a.addresses,bits))
    result = design.interval(rows,a.total,a.target_rmse,bits)
    return [dict(method=a.method,boards=n,bits=bits,**result)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group()
    group.add_argument('--view',choices=VIEWS)
    group.add_argument('--schedule',action='store_true')
    group.add_argument('--scores',help='JSON file or - for stdin')
    p.add_argument('--method',help='Live methods: stable512, stable40, staged, cold2, distinct')
    p.add_argument('--sample',help='pooled (default), fresh, confirm, or a repeat seed')
    p.add_argument('--chip')
    p.add_argument('--target-rmse',type=float,choices=tuple(rule.PREFIX))
    p.add_argument('--stop',choices=('all','early','24','36','48'))
    p.add_argument('--total',type=int,help='Prefix audit population size')
    p.add_argument('--seed',type=int)
    p.add_argument('--addresses',type=int,help='Usable bits per record')
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    a = p.parse_args()
    try:
        rows = live(a) if a.schedule or a.scores is not None else report(a)
        display.show(rows,a.format,None)
    except (OSError,ValueError,OverflowError) as exc:
        p.error(str(exc))


if __name__=='__main__':
    main()
