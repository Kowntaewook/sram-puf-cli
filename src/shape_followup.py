"""Post-hoc precision check. Never used to choose a rule or replace the main study."""
from concurrent.futures import ProcessPoolExecutor
import sys

import shape_report as report
import shape_study as study
import taltech as t

TRIALS = 100000
SEEDS = dict(main=20270209,peaks=20270210,atan=20270211)


def jobs():
    for stage,ctx,(cases,panel,y) in study.jobs():
        if stage!='fresh' or ctx[0]!='holdout':
            continue
        m = cases[0]
        group = study.old.policy.PANELS[m['panel']]
        kind = m['sample']
        if ((kind=='main' and m['family']!='original' and (group=='STM32' or m['scenario']=='two_modes'))
                or kind=='atan' or (kind=='peaks' and group=='XMC')):
            yield 'repeat',ctx,([dict(c,seed=SEEDS[kind],trials=TRIALS) for c in cases],panel,y)


def write(rows):
    if len(rows)!=92 or sum(bool(r.flags) for r in rows)!=18:
        raise ValueError('추가 반복 조건이 다릅니다.')
    tables = []
    sets = [('stm32',[r for r in rows if r.subset=='changed' and r.group=='STM32']),
            ('stm_other',[r for r in rows if r.subset=='changed' and r.group=='STM32'
                          and r.scenario!='two_modes']),
            ('two_modes',[r for r in rows if r.scenario=='two_modes']),
            ('atan',[r for r in rows if r.subset=='atan']),
            ('xmc_peaks',[r for r in rows if r.subset=='peaks'])]
    for flag in ('rmse7','rate4','extra9'):
        sets.append((flag,[r for r in rows if flag in r.flags]))
    for name,part in sets:
        macro = name in ('two_modes','atan')
        for method in ('route','full','compact'):
            tables.append(dict(subset=name,seed=part[0].seed if len({r.seed for r in part})==1 else 'mixed',
                               **report.summary(part,method,macro)))
    detail = [dict(panel=r.panel,subset=r.subset,scenario=r.scenario,seed=r.seed,trials=r.n,
                   target_rmse_pp=r.target,flags='+'.join(r.flags),
                   **{k+'_'+field:x for k in ('route','compact','full','shape')
                      for field,x in zip(report.FIELDS,r.scores[k])}) for r in rows]
    study.OUT.mkdir(parents=True,exist_ok=True)
    (study.OUT/'repeat.csv').write_bytes(t.csv_bytes(tables))
    (study.OUT/'repeat_conditions.csv').write_bytes(t.csv_bytes(detail))


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 4) as pool:
        write([r for group in pool.map(study.evaluate,list(jobs())) for r in group])
