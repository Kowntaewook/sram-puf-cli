"""Post-hoc precision check of the frozen rule, separate from the planned samples."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import math

import refine as cli
import refine_study as study

SEEDS = range(20270117,20270127)


def jobs():
    # Fix the union of the losses on fresh and the eight high-dispersion m2_a cases.
    cases = {study.key(r) for r in cli.saved('losses','fresh') if r['family']!='original'}
    cases.update(study.key(r) for r in cli.saved('m2-high','rfcheck'))
    if len(cases)!=18:
        raise ValueError('추가 확인 대상이 달라졌습니다.')
    base = study.jobs(study.verify(),study.baseline()[1])
    for m,p,y in base:
        if m['sample']=='main' and study.key(m) in cases:
            for seed in SEEDS:
                yield dict(m,sample=f'extra{seed}',seed=seed,trials=100000),p,y


def combine(rows):
    """Pool equal-size replicates using sums of squares, not the average RMSE."""
    if {r['seed'] for r in rows}!=set(SEEDS) or len(rows)!=len(SEEDS):
        raise ValueError('시드별 반복을 확인해 주세요.')
    r = rows[0]
    out = {k:r[k] for k in ('panel','reference','scenario','target_rmse_pp')}
    n = sum(x['trials'] for x in rows)
    out['trials'] = n
    for method in study.TRACKED:
        sq = math.fsum(x[method+'_rmse_pp']**2*x['trials'] for x in rows)
        over = sum(round(x[method+'_exceed_pct']*x['trials']/100) for x in rows)
        out[method+'_rmse_pp'] = math.sqrt(sq/n)
        out[method+'_exceed_pct'] = 100*over/n
    for m in study.TRACKED[:-1]:
        saved = sum(x[m+'_saved'] for x in rows)
        created = sum(x[m+'_created'] for x in rows)
        net = created-saved
        gain = -net/n
        out[m+'_net_events'] = net
        out[m+'_mcse_events'] = n*math.sqrt(max(0.,(saved+created)/n-gain**2)/(n-1))
        out[m+'_rmse_delta_pp'] = out['refine_rmse_pp']-out[m+'_rmse_pp']
        diffs = [x[m+'_gain_pp2'] for x in rows]
        mean = math.fsum(diffs)/len(rows)
        ss = math.fsum(x['trials']*((x['trials']-1)*x[m+'_mcse_pp2']**2+(d-mean)**2)
                       for x,d in zip(rows,diffs))
        out[m+'_mse_delta_pp2'] = -mean
        out[m+'_mcse_pp2'] = math.sqrt(ss/(n*(n-1)))
        check = out['refine_exceed_pct']-out[m+'_exceed_pct']
        if abs(check-100*net/n)>1e-12 or abs(out[m+'_rmse_pp']**2-out['refine_rmse_pp']**2-mean)>1e-12:
            raise ValueError('시드 합산 결과가 일치하지 않습니다.')
    return out


def run():
    groups = defaultdict(list)
    with ProcessPoolExecutor(max_workers=6) as pool:
        for result in pool.map(study.evaluate,study.batches(list(jobs()))):
            for row,_,_ in result:
                study.validate(row,{})
                groups[study.key(row)].append(row)
    if len(groups)!=18:
        raise ValueError('조건 수가 다릅니다.')
    rows = [r for k in sorted(groups) for r in sorted(groups[k],key=lambda r:r['seed'])]
    pooled = [combine(groups[k]) for k in sorted(groups)]
    for name,data in (('followup',rows),('pooled',pooled)):
        (study.OUT/(name+'.csv')).write_bytes(study.t.csv_bytes(data))


if __name__=='__main__':
    run()
