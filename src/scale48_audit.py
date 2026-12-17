"""Separate historical bias shifts and calibrate the width on development draws."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import ceil

import scale48_report as report

import numpy as np

import scale48_fit as fit
from scale48_study import assignments, intervals, rule, verify, write
from narrow48_audit import rare_draws

ORDINARY = 100000
RARE = 18000


def calibrate(panel, w, boards, cols, conditional):
    f,x,v,stops = assignments(panel,w,boards,cols)
    for t,ns in stops.items():
        if conditional and t!=.5:
            continue
        bank = intervals(panel,w,f,boards,x,v,t,ns)
        n = rule.PREFIX[t]
        y = f[boards[:,:n]]
        noise = (y*(100-y)).mean(1)/(n*rule.prior.BITS)
        _, var = rule.prior.old.old.anchor(n,t,ns,np.median(y,axis=1))
        strata = [(48,ns==48)] if conditional else fit.old.study.old.strata(ns)
        for stop,mask in strata:
            if not conditional and stop==48 and t==.5:
                continue
            for control,method in rule.PAIRS:
                half = bank[control][1,mask]
                old_error = abs(bank[control][0,mask])
                error = abs(bank[method][0,mask])
                base = half*np.sqrt((var/(noise+var))[mask])
                yield dict(panel=panel+'_'+w, target=t, stop=stop, method=method,
                           trials=len(error), noise_share=float((noise/(noise+var))[mask].mean()),
                           old_ratio95=float(np.quantile(old_error/half,.95)),
                           ratio95=float(np.quantile(error/half,.95)),
                           ratio96=float(np.quantile(error/half,.96)),
                           without_noise_pct=100*float(((base>0)&(error<=base)).mean()))
            if w in fit.prev.EXTRA:
                break


def primary(job):
    panel,w = job
    seed = fit.prev.SEEDS['fresh']*100
    if panel=='XMC2015':
        boards,cols,_ = fit.old.study.fit.draw15(seed,ORDINARY)
    else:
        boards,cols = fit.budget.draw(panel,seed,ORDINARY)
    return list(calibrate(panel,w,boards,cols,False))


def calibration(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [(p,w) for p in fit.old.PANELS for w in fit.WINDOWS]
        for block in pool.map(primary,jobs):
            yield from block
    for p,w,b,c in rare_draws(RARE):
        yield from calibrate(p,w,b,c,True)

def ablation(stats):
    focus = {(r['panel'],r['target'],r['stop']) for r in report.historical() if r['focus']}
    for name,b in fit.solve(stats).items():
        np.testing.assert_allclose(b,rule.models()[name],rtol=1e-6,atol=1e-7)
    narrow = np.array([*rule.old.old.fallback(),*([0.]*(rule.SIZE-rule.old.old.SIZE))])
    bridge = np.array([*rule.old.fallback(),*([0.]*len(rule.LEVELS))])
    new = np.array(rule.fallback())
    original = fit.full(stats,False,.00075,.00000025)
    np.testing.assert_allclose(original[:rule.old.SIZE],rule.old.models()['joint'],atol=1e-7,rtol=1e-6)
    shared = dict(narrow_year=narrow, bridge_year=bridge, scale_year=new,
                  bridge=original, penalty=fit.full(stats,False), scale=rule.models()['joint'])
    for key in sorted(stats):
        panel,t,stop = key
        q = stats[key]/stats[key][1,1]
        w = panel[8:]
        previous = np.array([*rule.old.models()[w],*([0.]*len(rule.LEVELS))])
        changes = (bridge-narrow)*q[1,1:]
        row = dict(panel=panel,target=t,stop=stop,focus=int(key in focus),
                   constant=changes[0], signal=changes[16], shape=changes[61])
        for label,v in {**shared, 'bridge_window':previous,
                        'equal_mix':previous+.5*(new-bridge), 'scale_window':rule.models()[w]}.items():
            b = np.r_[1.,v]
            row[label+'_bias'] = q[1]@b
            row[label+'_rmse'] = np.sqrt(b@q@b)
        yield row


def save_calibration(rows):
    for method,factor in rule.FACTORS.items():
        block = [r for r in rows if r['method']==method]
        if len({(r['panel'],r['target'],r['stop']) for r in block})!=176:
            raise ValueError('Incomplete calibration set.')
        suggested = (ceil(max(r['ratio95'] for r in block)*100)+1)/100
        if suggested != factor:
            raise ValueError('Development quantile does not reproduce the frozen factor.')
        for r in block:
            r['factor'] = factor
    write('calibration',rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    write('ablation',list(ablation(fit.collect(args.workers))))
    save_calibration(list(calibration(args.workers)))
