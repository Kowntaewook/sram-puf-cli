"""Reconstruct the historical regressions and report coverage, bias and RMSE."""
from collections import defaultdict
from statistics import fmean, NormalDist

import moment48_method as rule
import tail48_report as prev
from tail48_report import cells, display, mcse, prior

METHODS = ('weighted', 'adjusted', 'deterministic', 'joint', 'omit_year', 'omit_window')
GROUPS = ('focus28','prior17','other27','rmse64','stops','24','36','48',
          'all','early','miss10','other46','extra','total')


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
    original = {(r['panel'],r['target'],r['stop']) for r in prev.read('diagnosis')
                if r['group']=='focus17'}
    for key, methods in cells(prev.read('xmc')).items():
        if not isinstance(key[2], int):
            continue
        w, c, t, a = (methods[m] for m in ('weighted','core','tail','adjusted'))
        higher = abs(a['bias_pp']) > abs(w['bias_pp'])
        if higher and key in original:
            raise ValueError('Historical sets overlap.')
        group = 'focus28' if higher else 'prior17' if key in original else 'other27'
        mse = a['rmse_pp']**2-w['rmse_pp']**2
        bias2 = a['bias_pp']**2-w['bias_pp']**2
        yield dict(panel=key[0], target=key[1], stop=key[2], group=group,
                   focus=int(higher), rmse_up=int(mse>0), weighted_bias=w['bias_pp'],
                   core_bias=c['bias_pp'], tail_bias=t['bias_pp'], adjusted_bias=a['bias_pp'],
                   abs_increase_pp=abs(a['bias_pp'])-abs(w['bias_pp']),
                   weighted_rmse=w['rmse_pp'], adjusted_rmse=a['rmse_pp'],
                   mse_change=mse, bias_squared_change=bias2, variance_change=mse-bias2,
                   core_mse_change=c['rmse_pp']**2-w['rmse_pp']**2,
                   tail_mse_change=t['rmse_pp']**2-w['rmse_pp']**2)


def groups(main, extra, sample='pooled'):
    old = {(r['panel'],r['target'],r['stop']):r for r in historical()}
    misses = {(r['panel'],r['target']) for r in prev.read('diagnosis') if r['group']=='miss10'}
    sets = defaultdict(list)
    grouped = defaultdict(dict)
    for r in main+extra:
        if r['sample']==sample:
            grouped[r['panel'],r['target'],r['stop']][r['method']] = r
    for key, bank in grouped.items():
        sets['total'].append(bank)
        if key in old:
            r = old[key]
            for group in ('stops', str(key[-1]), r['group']):
                sets[group].append(bank)
            if r['rmse_up']:
                sets['rmse64'].append(bank)
        elif 'source' in bank['joint']:
            sets[key[-1]].append(bank)
        else:
            sets['extra'].append(bank)
            sets['miss10' if key[:2] in misses else 'other46'].append(bank)
    for group,n in zip(GROUPS,(28,17,27,64,72,24,24,24,24,24,10,46,56,176),strict=True):
        if len(sets[group])!=n:
            raise ValueError(f'Unexpected cell count for {group}.')
    return sets


def diagnosis(sets):
    z = NormalDist().inv_cdf(1-.05/(4*176))
    for group in ('focus28','prior17','other27','all','early','miss10','other46'):
        for bank in sets[group]:
            a,b = bank['adjusted'],bank['joint']
            gain = abs(a['bias_pp'])-abs(b['bias_pp'])
            margin = z*(mcse(a)+mcse(b))
            yield dict(group=group, focus=int(group=='focus28'), panel=b['panel'],
                       target=b['target'], stop=b['stop'], source=b.get('source','extra'),
                       trials=b['trials'], adjusted_bias=a['bias_pp'], joint_bias=b['bias_pp'],
                       abs_gain_pp=gain, gain_lower_pp=gain-margin, gain_upper_pp=gain+margin,
                       adjusted_rmse=a['rmse_pp'], joint_rmse=b['rmse_pp'],
                       rmse_gain_pp=a['rmse_pp']-b['rmse_pp'],
                       both=int(gain>0 and a['rmse_pp']>b['rmse_pp']),
                       bias_delta_mcse_pp=b['bias_delta_mcse_pp'], mse_delta=b['mse_delta'],
                       mse_delta_mcse=b['mse_delta_mcse'], previous_pct=a['coverage_pct'],
                       coverage_pct=b['coverage_pct'], low_pct=b['low_pct'], high_pct=b['high_pct'],
                       simultaneous_low_pct=b['simultaneous_low_pct'], width_pp=b['width_pp'],
                       previous_width_pp=a['width_pp'], near=b['near'])


def summary(sets, sample):
    for group in GROUPS:
        for method in METHODS:
            rows = [m[method] for m in sets[group]]
            gains = [(abs(m['adjusted']['bias_pp'])-abs(m[method]['bias_pp']),
                      m['adjusted']['rmse_pp']-m[method]['rmse_pp']) for m in sets[group]]
            label = int(group) if group.isdigit() else group
            yield dict(sample=sample, group=label, method=method, cells=len(rows),
                       observed95=sum(r['observed95'] for r in rows),
                       lower95=sum(r['lower95'] for r in rows),
                       simultaneous95=sum(r['simultaneous95'] for r in rows),
                       near=sum(r['near'] for r in rows),
                       abs_bias_pp=fmean(abs(r['bias_pp']) for r in rows),
                       rmse_pp=fmean(r['rmse_pp'] for r in rows),
                       width_pp=fmean(r['width_pp'] for r in rows),
                       bias_better=sum(x>0 for x,y in gains), rmse_better=sum(y>0 for x,y in gains),
                       both=sum(x>0 and y>0 for x,y in gains),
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
    from moment48_study import verify, write
    verify()
    main, extra = list(primary()), read('extra')
    runs = {s:groups(main,extra,s) for s in ('fresh','confirm','pooled')}
    write('xmc', main)
    write('historical', list(historical()))
    write('diagnosis', list(diagnosis(runs['pooled'])))
    write('summary', [r for sample,sets in runs.items() for r in summary(sets,sample)])
    write('budget', list(budgets()))
