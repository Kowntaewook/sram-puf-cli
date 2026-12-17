"""Report paired differences, keeping hardware groups as the outer unit."""
from collections import defaultdict
import json
import math
from statistics import fmean

import compact_policy as p
import compact_study as study
import taltech as t

METHODS = ('compact','unprotected','selector','transfer','raw','median','trimmed')
SETS = ('changed','original','stress','peaks')


def aggregate(rows,method,choices,fixed,pooled=False):
    def mask(r):
        if method in ('compact','unprotected'):
            return choices[study.FIXED if fixed else r.group][int(method=='unprotected')]
        return method

    by_group = defaultdict(list)
    for row in rows:
        by_group['all' if pooled else row.group].append(row)

    def macro(fn):
        return fmean(fmean(map(fn,group)) for group in by_group.values())

    def estimate(i):
        pairs = {r:r.delta(mask(r),i) for r in rows}
        return tuple(macro(lambda r:pairs[r][k]) for k in (0,1))

    def jackknife(values):
        avg = fmean(values)
        return math.sqrt((len(values)-1)/len(values)*math.fsum((v-avg)**2 for v in values))

    # Match draw indices across targets and panels, including paired omissions.
    rmse,rate = (macro(lambda r:r.full[k]) for k in (0,1))
    x,y = estimate(None)
    sx,sy = (jackknife(a) for a in zip(*(estimate(i) for i in range(p.BLOCKS))))
    changes = [r.delta(mask(r)) for r in rows]
    return dict(conditions=len(rows),trials=sum(r.n for r in rows),
                full_rmse_pp=rmse,rmse_pp=rmse+x,rmse_delta_pp=x,rmse_mcse_pp=sx,
                full_exceed_pct=rate,exceed_pct=rate+y,exceed_delta_pp=y,exceed_mcse_pp=sy,
                rmse_wins=sum(dx < -p.TOL for dx,_ in changes),
                rmse_losses=sum(dx > p.TOL for dx,_ in changes),
                exceed_wins=sum(dy < -p.TOL for _,dy in changes),
                exceed_losses=sum(dy > p.TOL for _,dy in changes),
                passes=int(max(x,y)<=p.TOL))


def condition(lane,r,removed):
    a,b = r.score(removed)
    rmse,rate = r.score('transfer')
    return dict(lane=lane,group=r.group,panel=r.panel,reference=r.ref,subset=r.subset,
                scenario=r.scenario,target_rmse_pp=r.target,seed=r.seed,trials=r.n,
                removed=p.label(removed),full_rmse_pp=r.full[0],rmse_pp=a,
                full_exceed_pct=r.full[1],exceed_pct=b,transfer_rmse_pp=rmse,
                transfer_exceed_pct=rate,**{'n_'+k:r.hits(k) for k in p.RULES})


def summaries(lane,rows,choices,summary,ablations,panels):
    replay = lane=='replay'
    fixed = lane!='holdout'
    for subset in (('changed','original','legacy101','main340') if replay else SETS):
        if subset=='legacy101':
            part = [r for r in rows if r.ref==101]
        elif subset=='main340':
            part = [r for r in rows if r.subset=='changed']
        else:
            part = [r for r in rows if r.subset==subset and r.ref==9]
        pooled = subset in ('legacy101','main340')
        for group in ('pooled',) if pooled else (*p.GROUPS,'macro'):
            block = part if group in ('macro','pooled') else [r for r in part if r.group==group]
            meta = dict(lane=lane,subset=subset,group=group)
            for method in METHODS if not replay else ('compact',):
                summary.append(dict(**meta,method=method,**aggregate(block,method,choices,fixed,pooled)))
            if pooled:
                continue
            for k in p.RULES:
                hits,new,saved = map(sum,zip(*(r.counts[k] for r in block)))
                ablations.append(dict(**meta,removed=k,hits=hits,created=new,saved=saved,
                                      **aggregate(block,(k,),choices,fixed)))
        for panel,group in p.PANELS.items():
            block = [r for r in part if r.panel==panel]
            if block:
                panels.append(dict(lane=lane,subset=subset,group=group,panel=panel,
                                   **aggregate(block,'compact',choices,fixed)))


def split_tables(fits,choices,grid,training,summary):
    splits,candidates = [],[]
    for fold in study.FOLDS:
        train = [g for g in p.GROUPS if g!=fold]
        rows = [r for r in training[fold] if r.subset=='changed' and r.ref==9]
        if set(r.group for r in rows)!=set(train):
            raise ValueError('훈련 집단이 일치하지 않습니다.')
        source = fits[fold]
        if source is None:
            history = study.rule.tail.history()
            source = p.Source(history.width,history.lower,history.upper,study.rule.rank.excess())
        fixed = fold==study.FIXED
        picked,naive = choices[fold]
        for s in grid[fold]:
            candidates.append(dict(fold=fold,chosen=int(s['removed']==p.label(picked)),**s))
        info = grid[fold][p.MASKS.index(picked)]
        row = next(r for r in summary if r['lane']==('fixed' if fixed else 'holdout')
                   and r['group']==('macro' if fixed else fold)
                   and r['subset']=='changed' and r['method']=='compact')
        splits.append(dict(fold=fold,train='+'.join(train),training_conditions=len(rows),
                           reference_source='XMC2015' if fixed else 'train',**source._asdict(),
                           removed=p.label(picked),kept=info['kept'],unprotected=p.label(naive),
                           eligible=sum(s['passes']*s['observed'] for s in grid[fold]),
                           train_rmse_pp=info['avg_rmse_pp'],train_exceed_pp=info['avg_exceed_pp'],
                           test_conditions=row['conditions'],test_rmse_pp=row['rmse_delta_pp'],
                           test_exceed_pp=row['exceed_delta_pp'],
                           gap_rmse_pp=row['rmse_delta_pp']-info['avg_rmse_pp'],
                           gap_exceed_pp=row['exceed_delta_pp']-info['avg_exceed_pp'],
                           **{'hits_'+k:sum(r.hits(k) for r in rows) for k in p.RULES}))
    return splits,candidates


def gaps(training,grid,choices,ablations):
    """Report all single-rule train/test differences, without re-selecting."""
    for r in ablations:
        fold = r['group']
        if r['lane']!='holdout' or fold not in p.GROUPS or r['subset']!='changed':
            continue
        k = r['removed']
        dev = grid[fold][p.MASKS.index((k,))]
        yield dict(fold=fold,removed=k,chosen=int(k in choices[fold][0]),
                   train_hits=sum(x.hits(k) for x in training[fold]),test_hits=r['hits'],
                   train_rmse_pp=dev['avg_rmse_pp'],train_exceed_pp=dev['avg_exceed_pp'],
                   test_rmse_pp=r['rmse_delta_pp'],test_exceed_pp=r['exceed_delta_pp'],
                   train_pass=dev['passes'],test_pass=r['passes'])


def transfer_losses(conditions):
    """Keep the historical comparison separate from the paired pruning objective."""
    for lane in ('replay','fixed','holdout'):
        rows = [r for r in conditions if r['lane']==lane and r['subset']=='changed']
        for group in ('all',*p.GROUPS):
            block = [r for r in rows if group=='all' or group==r['group']]
            record = dict(lane=lane,group=group,conditions=len(block))
            for name,field in (('rmse','rmse_pp'),('exceed','exceed_pct')):
                def losses(prefix):
                    return {i for i,r in enumerate(block)
                            if r[prefix+field]-r['transfer_'+field]>p.TOL}
                old,new = losses('full_'),losses('')
                record.update({name+'_before':len(old),name+'_after':len(new),
                               name+'_new':len(new-old),name+'_resolved':len(old-new)})
            yield record


def write(fits,choices,grid,training,held):
    outer = [r for g in p.GROUPS for r in held[g]]
    fixed = held[study.FIXED]
    def index(rows):
        return {(r.panel,r.subset,r.scenario,r.target):(r.seed,r.n,r.stops) for r in rows}
    if (len(outer)!=656 or len(fixed)!=656 or len(index(outer))!=656 or index(outer)!=index(fixed)
            or any(r.group!=g for g in p.GROUPS for r in held[g])):
        raise ValueError('홀드아웃과 고정 방식의 조건 또는 종료가 다릅니다.')
    summary,ablations,panels,conditions = [],[],[],[]
    for lane,rows in (('holdout',outer),('fixed',fixed),('replay',training[study.FIXED])):
        summaries(lane,rows,choices,summary,ablations,panels)
        for r in rows:
            removed = choices[r.group if lane=='holdout' else study.FIXED][0]
            conditions.append(condition(lane,r,removed))
    splits,grid_table = split_tables(fits,choices,grid,training,summary)
    differences = list(gaps(training,grid,choices,ablations))
    spec = dict(freeze=study.FREEZE,inputs=study.HASHES,seeds=p.SEEDS,trials=p.TRIALS,
                blocks=p.BLOCKS,rules=p.RULES,panels=p.PANELS,
                evaluations={k:sum(r.n for r in rows) for k,rows in training.items()},
                held_per_lane=sum(r.n for r in outer),replayed=len(training[study.FIXED]))
    study.OUT.mkdir(parents=True,exist_ok=True)
    for name,rows in (('splits',splits),('grid',grid_table),('summary',summary),
                      ('ablations',ablations),('panels',panels),('conditions',conditions),('gaps',differences),
                      ('transfer',list(transfer_losses(conditions)))):
        (study.OUT/(name+'.csv')).write_bytes(t.csv_bytes(rows))
    (study.OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')
