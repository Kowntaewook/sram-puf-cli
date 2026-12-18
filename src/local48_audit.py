"""Rebuild the historical widths and decompose shifts on the original draws."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import ceil

import numpy as np

import local48_fit as refit
import scale48_fit as fit
from local48_study import assignments, inputs, rule, verify, write
from narrow48_audit import rare_draws

ORDINARY = 100000
RARE = 18000


def calibrate(panel, w, boards, cols, conditional):
    f,x,v,stops = assignments(panel,w,boards,cols)
    for t,ns in stops.items():
        if conditional and t!=.5:
            continue
        estimates,terms,med,iqr,base = inputs(panel,w,f,boards,x,v,t,ns)
        strata = [(48,ns==48)] if conditional else fit.old.study.old.strata(ns)
        for stop,mask in strata:
            if not conditional and stop==48 and t==.5:
                continue
            for control,method in rule.PAIRS:
                scale = rule.shape(method,terms[5],iqr,terms[16],estimates[method]-med)[mask]
                before = abs(estimates[control][mask]-f.mean())/base[mask]
                ratio = abs(estimates[method][mask]-f.mean())/base[mask]
                miss = before > rule.old.FACTORS[control]
                yield dict(panel=panel+'_'+w, target=t, stop=stop, method=method,
                           prefix=rule.PREFIX[t], trials=len(ratio), previous_misses=int(miss.sum()),
                           iqr=iqr[mask].mean(), missed_iqr=iqr[mask][miss].mean() if miss.any() else '',
                           previous_ratio95=np.quantile(before,.95)/rule.old.FACTORS[control],
                           uniform95=np.quantile(ratio,.95), adaptive95=np.quantile(ratio/scale,.95),
                           mean_multiplier=np.average(scale,weights=base[mask]))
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


def thresholds(rows):
    def limit(group,field):
        return (ceil(100*max(r[field] for r in group))+1)/100
    uniform, adaptive = {}, {}
    for _,method in rule.PAIRS:
        block = [r for r in rows if r['method']==method]
        if len(block)!=176 or len({(r['panel'],r['target'],r['stop']) for r in block})!=176:
            raise ValueError('Incomplete calibration set.')
        uniform[method] = limit(block,'uniform95')
        adaptive[method] = {n:limit([r for r in block if r['prefix']==n],'adaptive95')
                            for n in sorted(set(rule.PREFIX.values()))}
    return uniform, adaptive


def ablation(stats):
    from local48_report import historical
    focus = {(r['panel'],r['target'],r['stop']) for r in historical() if r['focus']}
    for name,b in refit.solve(stats).items():
        np.testing.assert_allclose(b,rule.models()[name],rtol=1e-6,atol=1e-7)
    bridge = np.array([*rule.old.old.fallback(), *([0.]*len(rule.old.LEVELS))])
    scale = np.array(rule.old.fallback())
    local = np.array(rule.fallback())
    for key in sorted(stats):
        panel,t,stop = key
        q = stats[key]/stats[key][1,1]
        previous = (scale-bridge)*q[1,1:]
        changes = (local-scale)*q[1,1:]
        row = dict(panel=panel,target=t,stop=stop,focus=int(key in focus),
                   constant=previous[0], signal=previous[16], pair_shape=previous[61],
                   tails=previous[[65,66,79]].sum(), new_constant=changes[0],
                   new_stop=changes[1]+changes[2], new_signal=changes[16], triple_shape=changes[63])
        for label,v in dict(bridge=bridge,scale=scale,local=local).items():
            b = np.r_[1.,v]
            row[label+'_bias'] = q[1]@b
            row[label+'_rmse'] = np.sqrt(b@q@b)
        yield row


def save_calibration(rows):
    if thresholds(rows) != (rule.UNIFORM,rule.ADAPTIVE):
        raise ValueError('Development quantiles disagree with frozen factors.')
    for r in rows:
        r['uniform_factor'] = rule.UNIFORM[r['method']]
        r['factor'] = rule.ADAPTIVE[r['method']][r['prefix']]
    write('calibration',rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    write('ablation',list(ablation(fit.collect(args.workers))))
    save_calibration(list(calibration(args.workers)))
