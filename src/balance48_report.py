"""Derive tables for the prespecified decision and the 21 historical failures."""
from collections import defaultdict
from statistics import fmean

import balance48_method as rule
import portable48 as display

taltech = display.taltech


def read(name, folder=rule.OUT):
    return [{k: display.parse(v) for k, v in row.items()}
            for row in taltech.read_csv(folder/(name+'.csv'))]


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


def summary(xmc, uno):
    groups = defaultdict(list)
    for r in xmc+uno:
        if r['sample'] == 'pooled':
            groups[r['panel'][:7] if 'stop' in r else 'UNO', r['method']].append(r)
    for (panel, method), rows in groups.items():
        def count(group):
            return f"{sum(r['near'] for r in group)}/{len(group)}" if group else None
        overall = [r for r in rows if r.get('stop', 'all') == 'all']
        early = [r for r in rows if r.get('stop') == 'early']
        by_stop = [r for r in rows if r.get('stop') in (24, 36, 48)]
        yield dict(panel=panel, method=method, overall=count(overall), early=count(early),
                   by_stop=count(by_stop), width_pp=fmean(r['width_pp'] for r in overall),
                   rmse_pp=fmean(r['rmse_pp'] for r in overall))


def changes(xmc, uno):
    def key(r, m):
        return r['panel'], r.get('target'), r.get('stop'), m
    current = {key(r, r['method']): r for r in xmc+uno if r['sample'] == 'pooled'}
    for name, method in [('nearby', 'balanced'), ('blind', 'complete')]:
        for old in read(name, rule.old.main.OUT):
            if old['sample'] != 'pooled' or old['method'] != name or old['near']:
                continue
            base = current[key(old, name)]
            new = current[key(old, method)]
            yield dict(panel=old['panel'], target=old.get('target'), stop=old.get('stop'),
                       method=method, historical_n=old['trials'], historical_pct=old['coverage_pct'],
                       historical_low=old['low_pct'], historical_high=old['high_pct'],
                       source=new.get('source', 'ordinary'), trials=new['trials'],
                       baseline_pct=base['coverage_pct'], baseline_near=base['near'],
                       baseline_bias=base['bias_pp'], baseline_miss_low=base['estimate_low_pct'],
                       baseline_miss_high=base['estimate_high_pct'], baseline_width=base['width_pp'],
                       **{k: new[k] for k in ('coverage_pct', 'low_pct', 'high_pct', 'near',
                                              'width_pp', 'rmse_pp', 'bias_pp', 'paired_mcse_pp')})


def costs():
    groups = defaultdict(list)
    for r in read('cost'):
        groups[r['panel'], r['target'], r['method']].append(r)
    for (p, t, m), rows in groups.items():
        n = sum(r['trials'] for r in rows)
        yield dict(panel=p, target=t, method=m, trials=n, unit=rows[0]['unit'],
                   peak=max(r['peak'] for r in rows),
                   **{k: sum(r[k]*r['trials'] for r in rows)/n
                      for k in ('boards', 'cycles', 'records', 'cost', 'added')})


def run():
    for name, digest in [
        ('nearby', '2cc9bf96453f00f41e4075016e0c2bf781d862d15889aaf471b03733868ab709'),
        ('blind', '1deac2e40c35a7df180a7c3e73d2ac2ea67faaa03c3a658d2f459807f0197194')
    ]:
        taltech.check_hash(rule.old.main.OUT/(name+'.csv'), digest)
    xmc, uno = list(primary()), read('uno')
    for name, rows in [('xmc', xmc), ('summary', summary(xmc, uno)),
                       ('changes', changes(xmc, uno)), ('budget', costs())]:
        (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(list(rows)))


if __name__ == '__main__':
    run()
