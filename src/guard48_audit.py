"""Check historical regressions and calibrate both width rules before replay."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import ceil

import numpy as np

import trim48_fit as fit
import guard48_fit as learn
from guard48_fit import rule
from guard48_study import assignments, verify, write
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
        vectors = learn.vectors(rule.models(),w,t)
        for (control,method),key,b in zip(rule.PAIRS,('joint',None,w),vectors,strict=True):
            before = a@(rule.old.models()[key] if key else rule.old.fallback())
            previous = rule.old.FACTORS[control][n]*rule.old.multiplier(control,a.T,iqr,before)
            shift = a@b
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
    def limits(cells,field):
        # An all/early envelope is a floor for each exact stop, including in extra windows.
        def margin(r):
            steps = 4 if r['trials']<6000 else (3 if r['trials']<20000 else 1)
            return (ceil(100*r[field])+steps)/100
        floor = max(margin(r) for r in cells if r['stop'] in ('all','early'))
        return tuple(max([floor]+[margin(r) for r in cells if r['stop']==k]) for k in (24,36,48))
    before,after = {},{}
    for _,method in rule.PAIRS:
        block = [r for r in rows if r['method']==method]
        if len(block)!=176 or len({(r['panel'],r['target'],r['stop']) for r in block})!=176:
            raise ValueError('Incomplete calibration set.')
        before[method],after[method] = {},{}
        for t in sorted(rule.PREFIX):
            cells = [r for r in block if r['target']==t]
            before[method][t] = limits(cells,'base95')
            after[method][t] = limits(cells,'new95')
    return before,after



def split02():
    """Recover exact-stop contributions to the extra window from its own development batch."""
    panel,w,t = 'XMC2015','block_02',.2
    seed = fit.prev.SEEDS['fresh']*100+6
    boards,cols,_ = fit.old.study.fit.draw15(seed,200000)
    f,x,v,stops = assignments(panel,w,boards,cols)
    ns = stops[t]
    for k in (24,36,48):
        selected = ns==k
        med,a,_,_ = fit.design(f,boards[selected],x[selected],v,panel,w,t,ns[selected])
        data = np.column_stack((med-f.mean(),a))
        yield (panel+'_'+w,t,k),data.T@data


def ablation(stats):
    from bridge48_report import read
    prior22 = {(r['panel'],r['target'],r['stop']) for r in read('diagnosis') if r['focus']}
    cells = {**stats,**dict(split02())}
    for panel,t,stop in prior22|{('XMC2016_block_04',.2,'all')}:
        if (panel,t,stop) in cells:
            continue
        if stop not in ('early','all') or t==.5:
            raise ValueError('Unexpected aggregate in development data.')
        levels = (24,36) if stop=='early' else (24,36,48)
        cells[panel,t,stop] = sum(stats[panel,t,k] for k in levels)
    local = np.pad(rule.old.old.fallback(),(0,rule.SIZE-rule.old.old.SIZE))
    trim = np.array(rule.old.fallback())
    reduced = trim.copy()
    reduced[1] = .008
    restored = trim.copy()
    restored[16] = .14
    uniform = learn.center(stats,weighted=False)
    # Exclusion affects the new center refit only. The historical pilot remains fixed.
    excluded = {p:learn.center({k:v for k,v in stats.items() if not k[0].startswith(p)})
                for p in fit.old.PANELS}
    for key in sorted(cells,key=lambda k:(k[0],k[1],str(k[2]))):
        panel,t,stop = key
        q = cells[key]/cells[key][1,1]
        diff = (trim-local)*q[1,1:]
        row = dict(panel=panel,target=t,stop=stop,prior22=int(key in prior22),
                   focus=int(key==('XMC2015_block_02',.2,'all')),
                   derived=int(key not in stats),trials=int(cells[key][1,1]),
                   schedule=diff[:4].sum(),dispersion=diff[6],limited=diff[16],
                   shape=diff[61]+diff[63],tails=diff[[65,66,79]].sum(),
                   clipped=diff[88]+diff[89])
        for label,v in dict(local=local,trim=trim,reduced_stop=reduced,restored_signal=restored,
                            uniform=uniform,guard=rule.fallback(),exclude=excluded[panel[:7]]).items():
            b = np.r_[1.,v]
            row[label+'_bias'] = q[1]@b
            row[label+'_rmse'] = np.sqrt(b@q@b)
        yield row


def save_calibration(rows):
    if thresholds(rows)!=(rule.BASELINE,rule.FACTORS):
        raise ValueError('Development quantiles disagree with frozen factors.')
    for r in rows:
        for key,table in [('baseline',rule.BASELINE),('factor',rule.FACTORS)]:
            for k,value in zip((24,36,48),table[r['method']][r['target']],strict=True):
                r[key+str(k)] = value
    write('calibration',rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    stats = fit.collect(args.workers)
    learn.check(stats)
    write('ablation',list(ablation(stats)))
    save_calibration(list(calibration(args.workers)))
