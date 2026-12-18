"""Aggregate fixed historical groups and paired comparisons for the XMC replay."""
from collections import defaultdict
from statistics import fmean, NormalDist

import local48_report as prev
from local48_report import cells, display, mcse, prior
import trim48_method as rule

QUADS = tuple(tuple(m+suffix for m in ('narrow','scale','local','trim'))
              for suffix in ('','_year','_window'))
METHODS = tuple(m for quad in QUADS for m in quad)
REFERENCE = {m:q[2] for q in QUADS for m in q}
COUNTS = dict(focus6=6, other170=170, window04=5, focus3=3, prior14=14, other8=8, prior22=22, rare=6, stops=72, all=24,
              early=24, extra=56, XMC2015=88, XMC2016=88, total=176)
COUNTS.update({str(n):24 for n in (24,36,48)})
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


def historical():
    source = {(r['panel'],r['target'],r['stop']):r for r in prev.read('diagnosis')
              if r['method']=='local_year'}
    affected = {(r['panel'],r['target'],r['stop']) for r in prev.historical() if r['prior14']}
    for key, bank in cells(prev.read('xmc')+prev.read('extra')).items():
        a,b = bank['scale_year'],bank['local_year']
        r = source[key]
        delta = b['bias_pp']-a['bias_pp']
        v = b['rmse_pp']**2-a['rmse_pp']**2
        bias2 = b['bias_pp']**2-a['bias_pp']**2
        focus = key in affected and r['abs_gain_pp']<0
        yield dict(panel=key[0], target=key[1], stop=key[2], source=b.get('source','extra'),
                   focus=int(focus), prior14=int(key in affected), prior3=r['focus'],
                   scale_bias=a['bias_pp'], local_bias=b['bias_pp'],
                   shift=delta, abs_increase_pp=abs(b['bias_pp'])-abs(a['bias_pp']),
                   increase_lower_pp=-r['gain_upper_pp'], increase_upper_pp=-r['gain_lower_pp'],
                   scale_rmse=a['rmse_pp'], local_rmse=b['rmse_pp'],
                   mse_change=v, bias2_change=bias2, variance_change=v-bias2,
                   constant_bias=b['bias_pp']-.003,
                   constant_rmse=(b['rmse_pp']**2-.006*b['bias_pp']+.000009)**.5)


def groups(main, extra, sample='pooled'):
    history = {(r['panel'], r['target'], r['stop']):r for r in historical()}
    earlier = {(r['panel'],r['target'],r['stop']) for r in prev.prev.prev.read('diagnosis') if r['focus']}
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
        sets[key[0][:7]].append(bank)
        sets['focus6' if h['focus'] else 'other170'].append(bank)
        if h['prior3']:
            sets['focus3'].append(bank)
        if h['focus'] and key[0]=='XMC2016_block_04':
            sets['window04'].append(bank)
        if h['prior14']:
            sets['prior14'].append(bank)
            if not h['focus']:
                sets['other8'].append(bank)
        if h['source']=='conditional':
            sets['rare'].append(bank)
        if key in earlier:
            sets['prior22'].append(bank)
        sets['extra' if h['source']=='extra' else str(key[2])].append(bank)
        if isinstance(key[2],int):
            sets['stops'].append(bank)
    for group, count in COUNTS.items():
        if len(sets[group])!=count:
            raise ValueError(f'Unexpected cell count for {group}.')
    return sets


def diagnosis(sets):
    # Simultaneous normal MC bounds for 352 mean errors within each scope.
    z = NormalDist().inv_cdf(1-.05/(4*176))
    for group in ('focus6','other170'):
        for bank in sets[group]:
            for first,earlier,control,method in QUADS:
                c,a,b = bank[earlier],bank[control],bank[method]
                gain = abs(a['bias_pp'])-abs(b['bias_pp'])
                margin = z*(mcse(a)+mcse(b))
                yield dict(group=group, focus=int(group=='focus6'), panel=b['panel'],
                           target=b['target'], stop=b['stop'], source=b.get('source','extra'),
                           trials=b['trials'], method=method, narrow_bias=bank[first]['bias_pp'],
                           scale_bias=c['bias_pp'], local_bias=a['bias_pp'], trim_bias=b['bias_pp'],
                           abs_gain_pp=gain, gain_lower_pp=gain-margin, gain_upper_pp=gain+margin,
                           narrow_rmse=bank[first]['rmse_pp'], scale_rmse=c['rmse_pp'],
                           local_rmse=a['rmse_pp'], trim_rmse=b['rmse_pp'],
                           rmse_gain_pp=a['rmse_pp']-b['rmse_pp'],
                           both=int(gain>0 and a['rmse_pp']>b['rmse_pp']),
                           bias_delta_mcse_pp=b['bias_delta_mcse_pp'], mse_delta=b['mse_delta'],
                           mse_delta_mcse=b['mse_delta_mcse'], previous_pct=a['coverage_pct'],
                           center_only_pct=b['cross_pct'], width_only_pct=a['cross_pct'],
                           coverage_pct=b['coverage_pct'], low_pct=b['low_pct'], high_pct=b['high_pct'],
                           simultaneous_low_pct=b['simultaneous_low_pct'], width_pp=b['width_pp'],
                           previous_width_pp=a['width_pp'], near=b['near'], wider_pct=b['wider_pct'],
                           rescaled_pct=b['rescaled_pct'], rescaled_width_pp=b['rescaled_width_pp'])


def summary(sets, sample):
    for group in GROUPS:
        for method in METHODS:
            rows = [m[method] for m in sets[group]]
            gains = [(abs(m[REFERENCE[method]]['bias_pp'])-abs(m[method]['bias_pp']),
                      m[REFERENCE[method]]['rmse_pp']-m[method]['rmse_pp']) for m in sets[group]]
            narrow,scale,_,_ = next(q for q in QUADS if method in q)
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
                       both=sum(x>0 and y>0 for x,y in gains), both_vs_narrow=retained(narrow),
                       both_vs_scale=retained(scale),
                       over99=sum(r['coverage_pct']>=99 for r in rows),
                       wider_pct=fmean(r['wider_pct'] for r in rows),
                       width_better=sum(m[method]['width_pp']<m[REFERENCE[method]]['width_pp'] for m in sets[group]),
                       rescaled_width_pp=fmean(r['rescaled_width_pp'] for r in rows),
                       rescaled_min=min(r['rescaled_pct'] for r in rows),
                       both_worse=sum(x<0 and y<0 for x,y in gains),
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
    from trim48_study import verify, write
    verify()
    main, extra = list(primary()), read('extra')
    runs = {s:groups(main,extra,s) for s in ('fresh','confirm','pooled')}
    write('xmc', main)
    write('historical', list(historical()))
    write('diagnosis', list(diagnosis(runs['pooled'])))
    write('summary', [r for sample,sets in runs.items() for r in summary(sets,sample)])
    write('budget', list(budgets()))
