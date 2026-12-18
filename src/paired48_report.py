"""Paired error changes, historical regressions, crossed coverage and matched cost."""
from collections import defaultdict
from statistics import fmean, NormalDist

import fold48_report as prev
from fold48_report import bounds, display, prior
import paired48_method as rule

FAMILIES = (('fold_year','guard_year','paired_year'),
            ('fold_buffered','legacy_excluded','paired_transfer'))
METHODS = tuple(m for family in FAMILIES for m in family)
REFERENCE = {m:q[0] for q in FAMILIES for m in q}
COUNTS = dict(transfer28=28,shared46=46,overlap=7,other148=148,other130=130,**prev.COUNTS)
GROUPS = tuple(COUNTS)


def read(name):
    return prior.read(name, rule.OUT)


def primary():
    def key(r):
        return r['panel'], r['sample'], r['method'], r['target'], r['stop']
    rare = {key(r): r for r in read('rare')}
    for row in read('ordinary'):
        if row['target'] == .5 and row['stop'] == 48:
            yield dict(rare.pop(key(row)), source='conditional')
        else:
            yield dict(row, source='ordinary')
    if rare:
        raise ValueError('Unmatched conditional cells.')


def key(r):
    return r['panel'],r['target'],r['stop']


def historical():
    """Select on the first fold study only. The later amendment changed widths only."""
    streams = {(key(r),r['method'],r['sample']):r for r in prev.read('xmc')+prev.read('extra')}
    for row in prev.read('diagnosis'):
        method,reference = row['method'],row['reference']
        transfer = method=='fold_excluded'
        def regression(x,y):
            return int(abs(y['bias_pp'])>abs(x['bias_pp']) and
                       (not transfer or y['rmse_pp']>x['rmse_pp']))
        both = [regression(streams[key(row),reference,s],streams[key(row),method,s])
                for s in ('fresh','confirm','pooled')]
        change = row['bias_pp']**2-row['previous_bias']**2
        mse = row['rmse_pp']**2-row['previous_rmse']**2
        focus = both[-1]
        group = 'transfer28' if transfer else 'shared46'
        yield dict(panel=row['panel'],target=row['target'],stop=row['stop'],source=row['source'],
                   method=method,reference=reference,group=group if focus else 'other',
                   focus=focus,previous_bias=row['previous_bias'],bias_pp=row['bias_pp'],
                   crossing=int(row['previous_bias']*row['bias_pp']<0),
                   increase_pp=-row['abs_gain_pp'],increase_lower_pp=-row['gain_upper_pp'],
                   increase_upper_pp=-row['gain_lower_pp'],previous_rmse=row['previous_rmse'],
                   rmse_pp=row['rmse_pp'],mse_change=mse,bias_squared_change=change,
                   variance_change=mse-change,mse_lower=-row['mse_gain_upper'],
                   mse_upper=-row['mse_gain_lower'],fresh=both[0],confirm=both[1])


def focus_keys():
    focus = {'transfer28':set(),'shared46':set()}
    for r in historical():
        if r['focus']:
            focus[r['group']].add(key(r))
    return focus


def groups(main, extra, sample='pooled'):
    history = {(r['panel'], r['target'], r['stop']):r for r in prev.read("historical")}
    focus = focus_keys()
    sets = defaultdict(list)
    grouped = defaultdict(dict)
    for r in main+extra:
        if r['sample']==sample:
            bank = grouped[r['panel'],r['target'],r['stop']]
            if r['method'] in bank:
                raise ValueError('Duplicate method within a cell.')
            bank[r['method']] = r
    if grouped.keys() != history.keys():
        raise ValueError('Cells changed since the historical comparison.')
    for key, bank in grouped.items():
        if set(bank) != set(METHODS):
            raise ValueError('Missing paired method.')
        h = history[key]
        sets['total'].append(bank)
        sets['transfer28' if key in focus['transfer28'] else 'other148'].append(bank)
        sets['shared46' if key in focus['shared46'] else 'other130'].append(bank)
        if all(key in v for v in focus.values()):
            sets['overlap'].append(bank)
        # Match the original exclusion diagnostic without the 48 overlapping aggregates.
        if h['source']=='extra' or isinstance(key[2],int):
            sets['core128'].append(bank)
        sets[key[0][:7]].append(bank)
        sets['seven' if h['focus'] else 'other169'].append(bank)
        sets['window02' if h['window02'] else 'other175'].append(bank)
        sets['focus6' if h['prior6'] else 'other170'].append(bank)
        if h['prior3']:
            sets['focus3'].append(bank)
        if h['prior6'] and key[0]=='XMC2016_block_04':
            sets['window04'].append(bank)
        if h['prior14']:
            sets['prior14'].append(bank)
            if not h['prior6']:
                sets['other8'].append(bank)
        if h['source']=='conditional':
            sets['rare'].append(bank)
        if h['prior22']:
            sets['prior22'].append(bank)
        sets['extra' if h['source']=='extra' else str(key[2])].append(bank)
        if isinstance(key[2],int):
            sets['stops'].append(bank)
    for group, count in COUNTS.items():
        if len(sets[group])!=count:
            raise ValueError(f'Unexpected cell count for {group}.')
    return sets


def diagnosis(sets):
    z = NormalDist().inv_cdf(1-.05/(2*176))
    focus = focus_keys()
    for bank in sets['total']:
        for control,earlier,method in FAMILIES:
            a,b,c = bank[control],bank[method],bank[earlier]
            lo,hi = bounds(a,b)
            gain = abs(a['bias_pp'])-abs(b['bias_pp'])
            group = 'shared46' if method=='paired_year' else 'transfer28'
            selected = key(b) in focus[group]
            train = 'both' if method=='paired_year' else next(
                p for p in rule.PANELS if not b['panel'].startswith(p))
            yield dict(group=group if selected else 'other',focus=int(selected),
                       panel=b['panel'],training=train,target=b['target'],stop=b['stop'],
                       source=b.get('source','extra'),trials=b['trials'],method=method,
                       reference=control,previous_bias=a['bias_pp'],bias_pp=b['bias_pp'],
                       abs_gain_pp=gain,gain_lower_pp=lo,gain_upper_pp=hi,
                       previous_rmse=a['rmse_pp'],rmse_pp=b['rmse_pp'],
                       rmse_gain_pp=a['rmse_pp']-b['rmse_pp'],
                       both=int(gain>0 and a['rmse_pp']>b['rmse_pp']),
                       mse_gain_lower=-b['mse_delta']-z*b['mse_delta_mcse'],
                       mse_gain_upper=-b['mse_delta']+z*b['mse_delta_mcse'],
                       earlier=earlier,earlier_bias=c['bias_pp'],earlier_rmse=c['rmse_pp'],
                       earlier_both=int(abs(b['bias_pp'])<abs(c['bias_pp']) and b['rmse_pp']<c['rmse_pp']),
                       earlier_worse=int(abs(b['bias_pp'])>abs(c['bias_pp']) and b['rmse_pp']>c['rmse_pp']),
                       previous_pct=a['coverage_pct'],center_only_pct=b['cross_pct'],
                       width_only_pct=a['cross_pct'],coverage_pct=b['coverage_pct'],
                       low_pct=b['low_pct'],simultaneous_low_pct=b['simultaneous_low_pct'],
                       previous_width_pp=a['width_pp'],width_pp=b['width_pp'],
                       wider_pct=b['wider_pct'],under=b['under'],over=b['over'])


def summary(sets, sample):
    for group in GROUPS:
        for method in METHODS:
            rows = [m[method] for m in sets[group]]
            gains = [(abs(m[REFERENCE[method]]['bias_pp'])-abs(m[method]['bias_pp']),
                      m[REFERENCE[method]]['rmse_pp']-m[method]['rmse_pp']) for m in sets[group]]
            def retained(earlier):
                return sum(abs(m[method]['bias_pp'])<abs(m[earlier]['bias_pp'])
                           and m[method]['rmse_pp']<m[earlier]['rmse_pp'] for m in sets[group])
            label = int(group) if group.isdigit() else group
            yield dict(sample=sample, group=label, method=method, reference=REFERENCE[method], cells=len(rows),
                       observed95=sum(r['observed95'] for r in rows),
                       lower95=sum(r['lower95'] for r in rows),
                       simultaneous95=sum(r['simultaneous95'] for r in rows),
                       near=sum(r['near'] for r in rows),
                       abs_bias_pp=fmean(abs(r['bias_pp']) for r in rows),
                       rmse_pp=fmean(r['rmse_pp'] for r in rows),
                       width_pp=fmean(r['width_pp'] for r in rows),
                       bias_better=sum(x>0 for x,y in gains), rmse_better=sum(y>0 for x,y in gains),
                       both=sum(x>0 and y>0 for x,y in gains), both_vs_legacy=retained('legacy_excluded'),
                       both_vs_guard=retained('guard_year'),
                       over99=sum(r['coverage_pct']>=99 for r in rows),
                       wider_pct=fmean(r['wider_pct'] for r in rows),
                       width_better=sum(m[method]['width_pp']<m[REFERENCE[method]]['width_pp'] for m in sets[group]),
                       both_worse=sum(x<0 and y<0 for x,y in gains),
                       mean_excess_pp=fmean(max(0.,r['coverage_pct']-95.) for r in rows),
                       coverage_mean=fmean(r['coverage_pct'] for r in rows),
                       coverage_min=min(r['coverage_pct'] for r in rows),
                       coverage_max=max(r['coverage_pct'] for r in rows),
                       simultaneous_min=min(r['simultaneous_low_pct'] for r in rows))


def budgets():
    groups = defaultdict(list)
    for r in read('cost'):
        groups[r['panel'][:7], r['method']].append(r)
    for (p, m), block in groups.items():
        n = sum(r['trials'] for r in block)
        yield dict(panel=p, method=m, trials=n, unit=block[0]['unit'],
                   peak=max(r['peak'] for r in block),
                   **{k: sum(r[k]*r['trials'] for r in block)/n
                      for k in ('boards','cycles','records','cost','added')})


if __name__ == '__main__':
    from paired48_study import verify, write
    verify()
    main, extra = list(primary()), read('extra')
    runs = {s:groups(main,extra,s) for s in ('fresh','confirm','pooled')}
    write('xmc', main)
    write('historical', list(historical()))
    write('diagnosis', list(diagnosis(runs['pooled'])))
    write('summary', [r for sample,sets in runs.items() for r in summary(sets,sample)])
    write('budget', list(budgets()))
