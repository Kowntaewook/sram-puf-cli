"""Paired family-level effects, protected conditions and branch attribution."""
from collections import Counter, defaultdict
import json
import math
from statistics import fmean

import shape_study as study
from shape_study import BLOCKS, GROUPS, METHODS, TOL
import taltech as t

FIELDS = ('rmse_pp','exceed_pct')
SUBSETS = ('changed','other300','two_modes','original','stress','peaks','atan','power',
           'rmse7','rate4','extra9','stm9','p6','main340','legacy101')


def validate(rows):
    saved,focus = study.baseline()
    seen = set()
    keys = defaultdict(set)
    stops = {}
    for r in rows:
        uid = r.sample,r.lane,r.k
        if uid in seen or sum(r.stops.values())!=r.n:
            raise ValueError('조건이 중복되거나 종료 횟수가 다릅니다.')
        seen.add(uid)
        keys[r.sample,r.lane].add(r.k)
        if stops.setdefault((r.sample,r.k),r.stops)!=r.stops:
            raise ValueError('두 평가 방식의 종료 대수가 다릅니다.')
        if r.sample!='fresh':
            prev = saved.pop(uid)
            if r.seed!=prev['seed'] or r.n!=prev['trials'] or any(
                    r.stops[n]!=prev['n'+str(n)] for n in r.stops):
                raise ValueError('기준 배정 또는 종료와 다릅니다.')
            for method in study.old.METHODS:
                if any(abs(x-prev[method+'_'+k])>TOL for x,k in zip(r.scores[method],FIELDS)):
                    raise ValueError((uid,method))
        if r.ref==101 and r.scores['shape']!=r.scores['route']:
            raise ValueError('101회 기준이 변경됐습니다.')
        if r.flags and r.lane=='holdout':
            base = 'compact' if r.subset=='changed' else 'full'
            for method in ('route','shape'):
                sq = math.fsum(d[method+'_sq'] for d in r.detail.values())
                net = sum(d[method+'_created']-d[method+'_saved'] for d in r.detail.values())
                if (abs(sq-(r.total[method][0]-r.total[base][0]))/r.n>TOL or
                        net!=r.total[method][1]-r.total[base][1]):
                    raise ValueError('분기별 오차 합이 다릅니다.')
    if saved or not set(focus)<=keys['fresh','holdout'] or not (
            keys['dev','holdout']<=keys['fresh','fixed']==keys['fresh','holdout']):
        raise ValueError('재현 또는 새 평가 목록이 다릅니다.')


def subsets(rows):
    for name in SUBSETS:
        if name=='other300':
            part = [r for r in rows if r.ref==9 and r.subset=='changed' and r.scenario!='two_modes']
        elif name=='two_modes':
            part = [r for r in rows if r.scenario=='two_modes']
        elif name in ('rmse7','rate4','extra9','stm9'):
            if rows[0].lane!='holdout' or rows[0].sample not in ('dev','fresh'):
                continue
            part = [r for r in rows if (name in r.flags if name!='stm9'
                                        else 'rmse7' in r.flags or 'rate4' in r.flags)]
        elif name=='p6':
            part = [r for r in rows if r.p6]
        elif name=='main340':
            part = [r for r in rows if r.sample=='replay' and r.subset=='changed']
        elif name=='legacy101':
            part = [r for r in rows if r.ref==101]
        else:
            part = [r for r in rows if r.ref==9 and r.subset==name]
        if part:
            yield name,part


def summary(rows,against,macro):
    groups = Counter(r.group if macro else 'pooled' for r in rows)
    weights = {r:1/(len(groups)*groups[r.group if macro else 'pooled']) for r in rows}

    def delta(i):
        total = [0.,0.]
        for r in rows:
            before = r.scores[against] if i is None else r.score(against,i)
            after = r.scores['shape'] if i is None else r.score('shape',i)
            for k in (0,1):
                total[k] += weights[r]*(after[k]-before[k])
        return total

    pair = delta(None)
    omissions = [delta(i) for i in range(BLOCKS)]
    out = dict(against=against,conditions=len(rows),trials=sum(r.n for r in rows))
    for k,field in enumerate(FIELDS):
        name = field.split('_')[0]
        out['before_'+field] = math.fsum(r.scores[against][k]*weights[r] for r in rows)
        out['shape_'+field] = math.fsum(r.scores['shape'][k]*weights[r] for r in rows)
        out[name+'_delta_pp'] = pair[k]
        avg = fmean(v[k] for v in omissions)
        out[name+'_mcse_pp'] = math.sqrt((BLOCKS-1)/BLOCKS*math.fsum((v[k]-avg)**2 for v in omissions))
        out[name+'_wins'] = sum(r.scores[against][k]-r.scores['shape'][k]>TOL for r in rows)
        out[name+'_losses'] = sum(r.scores['shape'][k]-r.scores[against][k]>TOL for r in rows)
    out['passes'] = int(max(pair)<=TOL)
    out['route_created'] = sum(r.changes['created'] for r in rows)
    out['route_saved'] = sum(r.changes['saved'] for r in rows)
    return out


def losses(rows,against):
    out = dict(against=against,conditions=len(rows))
    for i,name in enumerate(('rmse','exceed')):
        def losing(method):
            return {r for r in rows if r.scores[method][i]-r.scores[against][i]>TOL}
        prev,new = losing('route'),losing('shape')
        out.update({name+'_before':len(prev),name+'_after':len(new),
                    name+'_resolved':len(prev-new),name+'_kept':len(prev&new),name+'_new':len(new-prev)})
    return out


def write(rows):
    validate(rows)
    groups = defaultdict(list)
    conditions,focus,causes,metrics,transitions = [],[],[],[],[]
    for r in rows:
        groups[r.sample,r.lane].append(r)
        meta = dict(sample=r.sample,lane=r.lane,subset=r.subset,group=r.group,panel=r.panel,
                    reference=r.ref,scenario=r.scenario,target_rmse_pp=r.target,seed=r.seed,trials=r.n)
        values = {m+'_'+k:x for m in METHODS for k,x in zip(FIELDS,r.scores[m])}
        conditions.append(dict(**meta,n24=r.stops[24],n36=r.stops[36],n48=r.stops[48],
                               **values,**{'n_'+k:r.actions[k] for k in study.rule.ACTIONS}))
        if not r.flags or r.lane!='holdout' or r.sample not in ('dev','fresh'):
            continue
        base = 'compact' if r.subset=='changed' else 'full'
        info = dict(**meta,flags='+'.join(r.flags),against=base)
        row = dict(info)
        for i,k in enumerate(FIELDS):
            for m in ('route','shape'):
                row[m+'_'+k] = r.scores[m][i]
                row[m+'_minus_base_'+k] = r.scores[m][i]-r.scores[base][i]
        focus.append(row)
        for (ref,prev,choice),d in sorted(r.detail.items()):
            part = dict(**info,full_rule=ref,route_rule=prev,shape_rule=choice,hits=d['n'],
                        mean_low=d['low']/d['n'],mean_high=d['high']/d['n'],
                        route_minus_base_estimate_pp=d['mean_move']/d['n'],
                        route_upper_created=d['upper'],route_lower_created=d['lower'])
            for m in ('route','shape'):
                part[m+'_minus_base_mse_pp2'] = d[m+'_sq']/r.n
                part[m+'_created'] = d[m+'_created']
                part[m+'_saved'] = d[m+'_saved']
            causes.append(part)

    for (sample,lane),records in groups.items():
        for subset,part in subsets(records):
            if subset in ('rmse7','rate4','stm9','extra9','p6','legacy101','main340'):
                blocks = [('pooled',part)]
            else:
                blocks = [('macro',part)]+[(g,[r for r in part if r.group==g]) for g in GROUPS]
            for group,block in blocks:
                if not block:
                    continue
                meta = dict(sample=sample,lane=lane,subset=subset,group=group)
                for method in ('route','full','compact','transfer','raw'):
                    metrics.append(dict(**meta,**summary(block,method,group=='macro')))
                    if method in ('full','compact','transfer'):
                        transitions.append(dict(**meta,**losses(block,method)))
    spec = dict(freeze=study.FREEZE,hashes=study.HASHES,seeds=study.SEEDS,blocks=BLOCKS,
                evaluations=[dict(sample=s,lane=l,conditions=len(b),trials=sum(r.n for r in b))
                             for (s,l),b in groups.items()],
                power_panels={sc:sorted({r.panel for r in rows if r.scenario==sc})
                              for sc in ('power0.9','power1.1')})
    study.OUT.mkdir(parents=True,exist_ok=True)
    for name,data in (('summary',metrics),('losses',transitions),('conditions',conditions),
                      ('focus',focus),('causes',causes)):
        (study.OUT/(name+'.csv')).write_bytes(t.csv_bytes(data))
    (study.OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')
