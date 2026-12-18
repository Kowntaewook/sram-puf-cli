"""Historical audits of term contributions, controls and calibration by training panel."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import ceil
import json

import numpy as np

import guard48_study as previous
import fold48_fit as learn
from guard48_study import fit, assignments
from narrow48_audit import rare_draws
from fold48_method import models, guard, MODEL, RADII, FACTORS

ORDINARY = 100000
RARE = 18000


def calibrate(panel,w,boards,cols,conditional):
    f,x,v,stops = assignments(panel,w,boards,cols)
    for t,ns in stops.items():
        if conditional and t!=.5:
            continue
        fields = []
        for j in range(0,len(ns),10000):
            part = slice(j,j+10000)
            med,a,h,iqr = previous.design(f,boards[part],x[part],v,panel,w,t,ns[part])
            shift = a@models()['shared'][str(t)]
            width = h*guard.multiplier('guard_year',a.T,iqr,shift)
            scores = [abs(med+shift-f.mean())/width]
            for variant in ('small','legacy','uniform'):
                scores.append(abs(med+a@models()[panel][variant]-f.mean()))
            fields.append(np.column_stack(scores))
        values = np.vstack(fields)
        strata = [(48,ns==48)] if conditional else fit.old.study.old.strata(ns)
        for stop,mask in strata:
            if not conditional and stop==48 and t==.5:
                continue
            block = values[mask]
            row = dict(panel=panel+'_'+w,target=t,stop=stop,trials=len(block),
                       shared95=np.quantile(block[:,0],.95))
            for i,variant in enumerate(('small','legacy','uniform'),1):
                for level in (95,98,99,99.5):
                    row[variant+str(level).replace('.','_')] = np.quantile(block[:,i],level/100)
            yield row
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
    for panel in fit.old.PANELS:
        keys = [(r['panel'],r['target'],r['stop']) for r in rows if r['panel'].startswith(panel+'_')]
        if len(keys)!=88 or len(set(keys))!=88:
            raise ValueError('Expected 88 distinct calibration cells per year.')
    shared = {}
    for t in sorted(guard.PREFIX):
        def margin(r):
            steps = 4 if r['trials']<6000 else (3 if r['trials']<20000 else 1)
            return (ceil(100*r['shared95'])+steps)/100
        shared[t] = tuple(max(margin(r) for r in rows
                              if r['target']==t and r['stop'] in ('all','early',k)) for k in (24,36,48))
    return shared,{p:source_width(rows,p) for p in fit.old.PANELS}


def source_width(rows,source):
    # Fixed radii depend on the training year and requested target only.
    panel = [r for r in rows if r['panel'].startswith(source+'_')]
    return {m:{t:ceil(200*max(r[m+'98'] for r in panel if r['target']==t))/200
               for t in sorted(guard.PREFIX)} for m in ('legacy','uniform','small')}


def audit(stats):
    """All controls use the same normalized cells as the previous exclusion check."""
    m = models()
    base = np.r_[1.,guard.fallback()]
    trim = np.r_[1.,guard.old.fallback()]
    no_boost = learn.blend(stats,protect=False)
    single = learn.blend(stats,updates=1)
    for source in fit.old.PANELS:
        train = {k:v for k,v in stats.items() if k[0].startswith(source+'_')}
        test = {k:v for k,v in stats.items() if k not in train}
        cells = learn.moments(train)
        a = cells[:,1]
        held = learn.moments(test)[:,1]
        legacy = np.r_[1.,m[source]['legacy']]
        small = np.r_[1.,m[source]['small']]
        weak = learn.previous.refit(cells,learn.SMALL,.005,1e-6,np.ones(len(a)))
        delta = held.mean(0)-a.mean(0)
        for ix in (62,78):
            yield 'shift',dict(source=source,term=ix,rank=int(np.linalg.matrix_rank(a[:,learn.previous.KEEP])),
                               reduced_rank=int(np.linalg.matrix_rank(a[:,learn.SMALL])),
                               train_min=a[:,ix].min(),train_max=a[:,ix].max(),
                               test_min=held[:,ix].min(),test_max=held[:,ix].max(),
                               old_coefficient=legacy[ix],weak_coefficient=weak[ix],new_coefficient=small[ix],
                               old_contribution=delta[ix]*legacy[ix],new_contribution=delta[ix]*small[ix],
                               median_change=delta[0],old_total_change=delta@legacy,new_total_change=delta@small)
        keep = [i for i in learn.previous.KEEP if i not in (62,78)]
        drop = learn.previous.refit(cells,keep,.005,1e-6,np.ones(len(a)))
        for key in sorted(test):
            panel,t,stop = key
            q = test[key]/test[key][1,1]
            row = dict(panel=panel,target=t,stop=stop,source=source,median_bias=q[1,0])
            diff = q[1]*(base-trim)
            for name,sl in [('schedule',slice(1,5)),('location',slice(5,23)),('triple',slice(23,62)),
                            ('profile',slice(62,73)),('residual',slice(73,85)),('bounded',slice(85,97))]:
                row[name] = diff[sl].sum()
            # Training performance for the panel of this row, never used at prediction time.
            same = m[panel[:7]]
            for name,b in dict(trim=trim,guard=base,legacy=legacy,small=small,drop=drop,weak=weak,
                               legacy_in=np.r_[1.,same['legacy']],small_in=np.r_[1.,same['small']],
                               uniform=np.r_[1.,m[source]['uniform']],
                               no_boost=np.r_[1.,no_boost[str(t)]],single=np.r_[1.,single[str(t)]],
                               shared=np.r_[1.,m['shared'][str(t)]]).items():
                row[name+'_bias'] = q[1]@b
                row[name+'_rmse'] = np.sqrt(b@q@b)
            yield 'ablation',row


def save(stats,rows):
    from fold48_study import write
    if thresholds(rows)!=(FACTORS,RADII):
        raise ValueError('Historical thresholds changed.')
    for group,values in learn.solve(stats).items():
        for k,b in values.items():
            np.testing.assert_allclose(b,models()[group][k],atol=1e-7,rtol=1e-6)
    outputs = {'ablation':[], 'shift':[]}
    for name,row in audit(stats):
        outputs[name].append(row)
    for name,block in outputs.items():
        write(name,block)
    write('calibration',rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--refit',action='store_true',help='Write fitted centers before locking.')
    args = parser.parse_args()
    previous.verify()
    stats = fit.collect(args.workers)
    if args.refit:
        MODEL.write_text(json.dumps(learn.solve(stats),indent=2)+'\n')
    else:
        from fold48_study import verify
        verify()
        save(stats,list(calibration(args.workers)))
