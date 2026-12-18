"""Paired XMC comparisons with separate references for source-only and shared training."""
from collections import defaultdict
from math import sqrt
from statistics import fmean, NormalDist

import guard48_report as prev
from local48_report import cells, display, mcse, prior
import fold48_method as rule

FAMILIES = (('guard_year','scale_year','local_year','trim_year','fold_year'),
            ('legacy_excluded','uniform_excluded','fold_excluded'))
METHODS = tuple(m for family in FAMILIES for m in family)
REFERENCE = {m:q[0] for q in FAMILIES for m in q}
COUNTS = dict(seven=7,other169=169,core128=128,**prev.COUNTS)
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


def bounds(a,b):
    """Simultaneous normal bounds for the paired absolute bias gain."""
    z = NormalDist().inv_cdf(1-.05/(4*176))
    diff_se = b['bias_delta_mcse_pp']
    sum_se = sqrt(max(0.,2*(mcse(a)**2+mcse(b)**2)-diff_se**2))
    d,s = a['bias_pp']-b['bias_pp'],a['bias_pp']+b['bias_pp']
    # For fixed sum or difference this function is monotone in the other variable.
    corners = [(abs(x+y)-abs(x-y))/2 for x in (d-z*diff_se,d+z*diff_se)
               for y in (s-z*sum_se,s+z*sum_se)]
    return min(corners),max(corners)


def historical():
    history = {(r['panel'],r['target'],r['stop']):r for r in prev.read('historical')}
    data = prev.read('xmc')+prev.read('extra')
    runs = {(r['panel'],r['target'],r['stop'],r['sample'],r['method']):abs(r['bias_pp'])
            for r in data if r['method'] in ('trim_year','guard_year')}
    dev = {(r['panel'],r['target'],r['stop']):r for r in read('ablation')}
    for key,bank in cells(data).items():
        a,b = bank['trim_year'],bank['guard_year']
        low,high = bounds(a,b)
        x,y = a['bias_pp'],b['bias_pp']
        h = history[key]
        info = dict(panel=key[0],target=key[1],stop=key[2],source=h['source'],
                    focus=int(abs(y)>abs(x)),window02=h['focus'],prior22=h['prior22'],
                    prior6=h['prior6'],prior3=h['prior3'],prior14=h['prior14'],
                    trim_bias=x,guard_bias=y,shift=y-x,abs_increase_pp=abs(y)-abs(x),
                    increase_lower_pp=-high,increase_upper_pp=-low,
                    trim_rmse=a['rmse_pp'],guard_rmse=b['rmse_pp'])
        for stream in ('fresh','confirm'):
            info[stream+'_increase'] = runs[key+(stream,'guard_year')]-runs[key+(stream,'trim_year')]
        info['development_increase'] = (abs(dev[key]['guard_bias'])-abs(dev[key]['trim_bias'])
                                        if key in dev else None)
        yield info


def groups(main, extra, sample='pooled'):
    history = {(r['panel'], r['target'], r['stop']):r for r in historical()}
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
    for group in ('seven','other169'):
        for bank in sets[group]:
            for family in FAMILIES:
                control,method = family[0],family[-1]
                a,b = bank[control],bank[method]
                lo,hi = bounds(a,b)
                gain = abs(a['bias_pp'])-abs(b['bias_pp'])
                train = 'both' if method=='fold_year' else next(
                    p for p in rule.PANELS if not b['panel'].startswith(p))
                yield dict(group=group,focus=int(group=='seven'),prior22=int(bank in sets['prior22']),
                           panel=b['panel'],training=train,target=b['target'],stop=b['stop'],
                           source=b.get('source','extra'),trials=b['trials'],method=method,
                           reference=control,previous_bias=a['bias_pp'],bias_pp=b['bias_pp'],
                           abs_gain_pp=gain,gain_lower_pp=lo,gain_upper_pp=hi,
                           previous_rmse=a['rmse_pp'],rmse_pp=b['rmse_pp'],
                           rmse_gain_pp=a['rmse_pp']-b['rmse_pp'],
                           both=int(gain>0 and a['rmse_pp']>b['rmse_pp']),
                           mse_gain_lower=-b['mse_delta']-z*b['mse_delta_mcse'],
                           mse_gain_upper=-b['mse_delta']+z*b['mse_delta_mcse'],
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
                       both=sum(x>0 and y>0 for x,y in gains), both_vs_trim=retained('trim_year'),
                       both_vs_scale=retained('scale_year'),both_vs_local=retained('local_year'),
                       both_vs_uniform=retained('uniform_excluded'),both_vs_guard=retained('guard_year'),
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
    from fold48_study import verify, write
    verify()
    main, extra = list(primary()), read('extra')
    runs = {s:groups(main,extra,s) for s in ('fresh','confirm','pooled')}
    write('xmc', main)
    write('historical', list(historical()))
    write('diagnosis', list(diagnosis(runs['pooled'])))
    write('summary', [r for sample,sets in runs.items() for r in summary(sets,sample)])
    write('budget', list(budgets()))
