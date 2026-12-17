"""Diagnose fixed groups from paired results. No board data are exported."""
from collections import defaultdict
import math
from statistics import fmean, NormalDist

import center48_report as historical
from center48_report import prior
import tail48_method as rule

display, taltech = prior.display, prior.taltech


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


def cells(rows):
    grouped = defaultdict(dict)
    for r in rows:
        if r['sample'] == 'pooled':
            grouped[r['panel'], r['target'], r['stop']][r['method']] = r
    return grouped


def groups(main, extra):
    old_main = cells(historical.read('xmc'))
    old_extra = cells(historical.read('extra'))
    sets = defaultdict(list)
    for key, methods in cells(main).items():
        stop = key[-1]
        sets[str(stop)].append(methods)
        if isinstance(stop, int):
            old = old_main[key]
            higher = abs(old['weighted']['bias_pp']) > abs(old['balanced']['bias_pp'])
            sets['stops'].append(methods)
            sets['focus17' if higher else 'other55'].append(methods)
    for key, methods in cells(extra).items():
        sets['extra'].append(methods)
        sets['other46' if old_extra[key]['weighted']['near'] else 'miss10'].append(methods)
    for name, n in [('focus17',17), ('other55',55), ('miss10',10), ('other46',46)]:
        if len(sets[name]) != n:
            raise ValueError(f'Unexpected size for {name}.')
    return sets


def mcse(r):
    return math.sqrt(max(0., r['rmse_pp']**2-r['bias_pp']**2)/(r['trials']-1))


def diagnosis(sets):
    for group in ('focus17', 'other55', 'miss10', 'other46', 'all', 'early'):
        exact = group in ('focus17', 'other55')
        extra = group in ('miss10', 'other46')
        old = cells(historical.read('extra' if extra else 'xmc'))
        family = 72 if exact else 56 if extra else 24
        z = NormalDist().inv_cdf(1-.05/(4*family))
        for bank in sets[group]:
            b, w, new = (bank[m] for m in ('balanced','weighted','adjusted'))
            key = w['panel'], w['target'], w['stop']
            prev = old[key]
            gain = abs(w['bias_pp'])-abs(new['bias_pp'])
            margin = z*(mcse(w)+mcse(new))
            yield dict(group=group, focus=int(group in ('focus17','miss10')),
                       panel=key[0], target=key[1], stop=key[2], source=w.get('source','extra'),
                       historical_balanced=prev['balanced']['bias_pp'],
                       historical_weighted=prev['weighted']['bias_pp'],
                       historical_coverage=prev['weighted']['coverage_pct'],
                       trials=w['trials'], balanced_bias=b['bias_pp'], weighted_bias=w['bias_pp'],
                       adjusted_bias=new['bias_pp'], abs_gain_pp=gain, gain_lower_pp=gain-margin,
                       gain_upper_pp=gain+margin, bias_delta_mcse_pp=new['bias_delta_mcse_pp'],
                       full_minus_anchor_pp=w['full_minus_anchor_pp'], residual_pp=w['residual_pp'],
                       previous_move_pp=w['bias_pp']-b['bias_pp'],
                       core_delta_pp=bank['core']['bias_delta_pp'], tail_delta_pp=bank['tail']['bias_delta_pp'],
                       weighted_coverage=w['coverage_pct'], weighted_near=w['near'],
                       weighted_low_miss=w['estimate_low_pct'], weighted_high_miss=w['estimate_high_pct'],
                       weighted_misses=w['trials']-w['hits'], weighted_tail_misses=w['tail_misses'],
                       tail_trials=w['tail_trials'], tail_misses=new['tail_misses'],
                       gained=new['gained'], lost=new['lost'], paired_mcse_pp=new['paired_mcse_pp'],
                       coverage_pct=new['coverage_pct'], low_pct=new['low_pct'], high_pct=new['high_pct'],
                       near=new['near'], width_pp=new['width_pp'], rmse_pp=new['rmse_pp'])


def summary(sets):
    for group in ('focus17','other55','stops','24','36','48','all','early','miss10','other46','extra'):
        for method in ('balanced','weighted','core','tail','adjusted'):
            block = sets[group]
            chosen = [m[method] for m in block]
            def worse(ref):
                return sum(abs(r[method]['bias_pp']) > abs(r[ref]['bias_pp']) for r in block)
            label = int(group) if group.isdigit() else group
            yield dict(group=label, method=method, cells=len(chosen), passed=sum(r['near'] for r in chosen),
                       abs_bias_pp=fmean(abs(r['bias_pp']) for r in chosen),
                       worse_weighted=worse('weighted'), worse_balanced=worse('balanced'),
                       width_pp=fmean(r['width_pp'] for r in chosen),
                       rmse_pp=fmean(r['rmse_pp'] for r in chosen),
                       coverage_min=min(r['coverage_pct'] for r in chosen),
                       coverage_max=max(r['coverage_pct'] for r in chosen),
                       below95=sum(r['coverage_pct'] < 95 for r in chosen))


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


def median_rate(frame, n):
    """Exact P(median > 3.6) for a uniform even prefix before conditioning on a stop."""
    y = sorted(frame)
    h = n//2
    count = 0
    for i in range(h-1, len(y)-h):
        for j in range(i+1, len(y)-h+1):
            if y[i]+y[j] > 7.2:
                count += math.comb(i, h-1)*math.comb(len(y)-1-j, h-1)
    return 100*count/math.comb(len(y), n)


def levels():
    """Post hoc check of how strongly the observable level separates the two years."""
    from statistics import median
    from center48_study import table, old, EXTRA
    for panel in old.PANELS:
        for window in sorted((*old.WINDOWS, *EXTRA)):
            frame = table(panel, window)[0].tolist()
            for n in sorted(set(rule.PREFIX.values())):
                yield dict(panel=panel+'_'+window, prefix=n, mean_minus_median=fmean(frame)-median(frame),
                           above_3_6_pct=median_rate(frame, n))


if __name__ == '__main__':
    from tail48_study import verify, write
    verify()
    xmc = list(primary())
    sets = groups(xmc, read('extra'))
    write('xmc', xmc)
    write('diagnosis', list(diagnosis(sets)))
    write('summary', list(summary(sets)))
    write('budget', list(budgets()))
    write('levels', list(levels()))
