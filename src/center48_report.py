"""Derive center48 tables from paired results. No board data are exported."""
from collections import defaultdict
import math
from statistics import fmean, NormalDist

import balance48_report as prior
import center48_method as rule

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


def by_condition(rows, stop):
    cells = defaultdict(dict)
    for r in rows:
        if r['sample'] == 'pooled' and r['stop'] == stop:
            cells[r['panel'], r['target']][r['method']] = r
    return cells


def diagnosis(rows):
    # Reconstruct E[M] from the historical anchor identity without reselecting any cells.
    from center48_study import table
    previous = prior.read('xmc')
    past = by_condition(previous, 'all')
    first = by_condition(previous, 24)
    for (p, t), group in by_condition(rows, 'all').items():
        key = p, t
        frame = table(p[:7], p[8:])[0]
        reference = float(frame.mean())
        prev = past[key]
        rate = first[key]['balanced']['trials']/prev['balanced']['trials']
        anchor = prev['anchor']['bias_pp']
        constant = .09+.10*3.6-.07*(t-.35)+.015*rate
        med = (reference+anchor-constant)/.9
        nearby, balanced = (prev[m]['bias_pp'] for m in ('nearby','balanced'))
        base, new = group['balanced'], group['weighted']
        # Simultaneous normal approximation for two signed means in each of 24 cells.
        # The triangle inequality remains valid across sign changes and near zero.
        def mcse(r):
            return math.sqrt(max(0., r['rmse_pp']**2-r['bias_pp']**2)/(r['trials']-1))
        gain = abs(base['bias_pp'])-abs(new['bias_pp'])
        margin = NormalDist().inv_cdf(1-.05/(2*48))*(mcse(base)+mcse(new))
        yield dict(panel=p, target=t, focus=int(abs(balanced)>abs(nearby)),
                   previous_nearby=nearby, previous_balanced=balanced, mean_minus_median=reference-med,
                   level_offset=.09-.10*(med-3.6), target_offset=-.07*(t-.35), stop_offset=.015*rate,
                   bit_residual=balanced-anchor, nearby_bias=group['nearby']['bias_pp'],
                   balanced_bias=base['bias_pp'], weighted_bias=new['bias_pp'],
                   abs_gain_pp=gain, gain_lower_pp=gain-margin, gain_upper_pp=gain+margin,
                   bias_delta_pp=new['bias_delta_pp'], bias_delta_mcse_pp=new['bias_delta_mcse_pp'],
                   width_pp=new['width_pp'], rmse_pp=new['rmse_pp'], near=new['near'])


def summary(rows, focus, extra):
    for name, selected in [('focus20', [r for r in rows if r['stop']=='all' and
                                       (r['panel'],r['target']) in focus]),
                           *[(stop, [r for r in rows if r['stop']==stop])
                             for stop in ('all', 'early', 24, 36, 48)],
                           ('extra', extra)]:
        for method in ('nearby', 'balanced', 'plain', 'uniform', 'weighted'):
            chosen = [r for r in selected if r['sample']=='pooled' and r['method']==method]
            yield dict(group=name, method=method, cells=len(chosen), passed=sum(r['near'] for r in chosen),
                       abs_bias_pp=fmean(abs(r['bias_pp']) for r in chosen),
                       width_pp=fmean(r['width_pp'] for r in chosen),
                       rmse_pp=fmean(r['rmse_pp'] for r in chosen),
                       coverage_min=min(r['coverage_pct'] for r in chosen),
                       coverage_max=max(r['coverage_pct'] for r in chosen))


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
    from center48_study import verify, write
    verify()
    xmc = list(primary())
    changes = list(diagnosis(xmc))
    focus = {(r['panel'], r['target']) for r in changes if r['focus']}
    if len(focus) != 20:
        raise ValueError('Historical focus changed.')
    write('xmc', xmc)
    write('diagnosis', changes)
    write('summary', list(summary(xmc, focus, read('extra'))))
    write('budget', list(budgets()))
