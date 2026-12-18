"""Check historical regressions and calibrate both width rules before replay."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import ceil

import numpy as np

import trim48_fit as fit
from trim48_study import assignments, rule, verify, write
from narrow48_audit import rare_draws

ORDINARY = 100000
RARE = 18000


def calibrate(panel, w, boards, cols, conditional):
    f,x,v,stops = assignments(panel,w,boards,cols)
    for t,ns in stops.items():
        if conditional and t!=.5:
            continue
        med,a,base,iqr = fit.design(f,boards,x,v,panel,w,t,ns)
        n = rule.PREFIX[t]
        for (control,method),key in zip(rule.PAIRS,('joint',None,w),strict=True):
            before = a[:,:rule.old.SIZE]@(rule.old.models()[key] if key else rule.old.fallback())
            previous = rule.old.ADAPTIVE[control][n]*rule.old.shape(control,a[:,5],iqr,a[:,16],before)
            shift = a@(rule.models()[key] if key else rule.fallback())
            pred = rule.multiplier(method,a.T,iqr,shift)
            strata = [(48,ns==48)] if conditional else fit.old.study.old.strata(ns)
            for stop,mask in strata:
                if not conditional and stop==48 and t==.5:
                    continue
                e = (med+shift-f.mean())[mask]
                original = (med+before-f.mean())[mask]
                h = (previous*base)[mask]
                new = (pred*base)[mask]
                yield dict(panel=panel+'_'+w,target=t,stop=stop,method=method,
                           prefix=n,trials=len(e),old_width_pp=2*h.mean(),
                           old_ratio95=np.quantile(abs(original)/h,.95),
                           previous_pct=100*(abs(original)<=h).mean(),
                           old_under=int((original < -h).sum()),old_over=int((original > h).sum()),
                           base95=np.quantile(abs(e)/h,.95),new95=np.quantile(abs(e)/new,.95),
                           mean_prediction_pp=new.mean(),mean_error_pp=abs(e).mean())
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
    def limit(group,field,step):
        return (ceil(step*max(r[field] for r in group))+1)/step
    before,after = {},{}
    for _,method in rule.PAIRS:
        block = [r for r in rows if r['method']==method]
        if len(block)!=176 or len({(r['panel'],r['target'],r['stop']) for r in block})!=176:
            raise ValueError('Incomplete calibration set.')
        before[method],after[method] = {},{}
        for n in sorted(set(rule.PREFIX.values())):
            cells = [r for r in block if r['prefix']==n]
            before[method][n] = limit(cells,'base95',100)
            after[method][n] = limit(cells,'new95',25)
    return before,after


def ablation(stats):
    from trim48_report import historical
    focus = {(r['panel'],r['target'],r['stop']) for r in historical() if r['focus']}
    cells = stats.copy()
    for panel,t,stop in focus:
        if stop=='all' and (panel,t,stop) not in cells:
            if t==.5:
                raise ValueError('Do not merge conditional draws into ordinary counts.')
            cells[panel,t,stop] = sum(stats[panel,t,k] for k in (24,36,48))
    scale = np.array(rule.old.old.fallback()+[0.]*(rule.SIZE-rule.old.SIZE))
    previous = np.array(rule.old.fallback()+[0.]*(rule.SIZE-rule.old.SIZE))
    attenuated = previous.copy()
    attenuated[63] = -.08
    proposed = np.array(rule.fallback())
    raw = proposed.copy()
    # Replace bounded deviations by their cross-cell means, preserving the average shift.
    means = np.mean([g[1,1:]/g[1,1] for g in stats.values()],axis=0)
    raw[0] += raw[88:90]@means[88:90]
    raw[88:90] = 0.
    for key in sorted(cells,key=lambda k:(k[0],k[1],str(k[2]))):
        panel,t,stop = key
        q = cells[key]/cells[key][1,1]
        change = (previous-scale)*q[1,1:]
        diff = (proposed-previous)*q[1,1:]
        row = dict(panel=panel,target=t,stop=stop,focus=int(key in focus),
                   derived=int(key not in stats),trials=int(cells[key][1,1]),
                   offset=change[0],stop_change=change[1]+change[2],
                   signal=change[16],triple_shape=change[63],
                   schedule=diff[:4].sum(), dispersion=diff[6], limited=diff[16],
                   shape=diff[61]+diff[63], tails=diff[[65,66,79]].sum(),
                   clipped=diff[88]+diff[89])
        for label,v in dict(scale=scale,local=previous,attenuated=attenuated,
                            constant_profile=raw,trim=proposed).items():
            b = np.r_[1.,v]
            row[label+'_bias'] = q[1]@b
            row[label+'_rmse'] = np.sqrt(b@q@b)
        yield row


def save_calibration(rows):
    if thresholds(rows)!=(rule.BASELINE,rule.FACTORS):
        raise ValueError('Development quantiles disagree with frozen factors.')
    for r in rows:
        r['baseline'] = rule.BASELINE[r['method']][r['prefix']]
        r['factor'] = rule.FACTORS[r['method']][r['prefix']]
    write('calibration',rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    stats = fit.collect(args.workers)
    fit.check(stats)
    write('ablation',list(ablation(stats)))
    save_calibration(list(calibration(args.workers)))
