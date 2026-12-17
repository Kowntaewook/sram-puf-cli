"""Reconcile old scores, then report paired selection effects by physical group."""
from collections import Counter, defaultdict
import json
import math
from statistics import fmean

import refine_study as baseline
import route_study as study
from route_study import BLOCKS, METHODS, TOL
import taltech as t


def check(rows):
    previous,focus = study.baseline()
    seen = set()
    stops = {}
    for r in rows:
        uid = r.sample,r.lane,r.k
        if uid in seen or sum(r.stops.values())!=r.n:
            raise ValueError('조건 중복 또는 종료 횟수 오류')
        seen.add(uid)
        if r.sample!='replay':
            if stops.setdefault((r.sample,r.k),r.stops)!=r.stops:
                raise ValueError('홀드아웃과 기존 기준에서 종료 횟수가 다릅니다.')
        if r.sample!='fresh':
            lane = 'replay' if r.sample=='replay' else r.lane
            row = previous[lane,r.k]
            if (r.seed,r.n,study.policy.label(r.mask))!=(row['seed'],row['trials'],row['removed']):
                raise ValueError('이전 배정 또는 제거 조합이 다릅니다.')
            for method in ('transfer','full','compact'):
                prefix = '' if method=='compact' else method+'_'
                if any(abs(x-row[prefix+k])>TOL for x,k in zip(r.scores[method],('rmse_pp','exceed_pct'))):
                    raise ValueError((method,uid))
        if r.ref==101 and not r.scores['full']==r.scores['route']==r.scores['compact']:
            raise ValueError('101회 기준 출력이 바뀌었습니다.')
        for method in ('route','compact'):
            if r.sample=='fresh' and method=='compact':
                continue
            sq = math.fsum(d[method+'_sq'] for d in r.details.values())
            if abs(sq/r.n-(r.total[method][0]-r.total['full'][0])/r.n)>TOL:
                raise ValueError('분기별 제곱오차 합이 일치하지 않습니다.')
    for sample,lane,n in (('replay','fixed',372),('prior','fixed',328),('prior','holdout',328)):
        if sum(r.sample==sample and r.lane==lane for r in rows)!=n:
            raise ValueError('기존 조건 수를 확인해 주세요.')
    for sample in ('prior','fresh'):
        groups = [{r.k for r in rows if r.sample==sample and r.lane==lane}
                  for lane in ('fixed','holdout')]
        if groups[0]!=groups[1] or not focus<=groups[0]:
            raise ValueError('고정 8개 또는 공통 평가 자료가 누락됐습니다.')


def compare(rows,against,macro):
    parts = defaultdict(list)
    for r in rows:
        parts[r.group if macro else 'all'].append(r)
    def mean(fn):
        return fmean(fmean(map(fn,part)) for part in parts.values())

    def delta(r,k):
        return r.scores['route'][k]-r.scores[against][k]

    def jackknife(v):
        avg = fmean(v)
        return math.sqrt((BLOCKS-1)/BLOCKS*math.fsum((x-avg)**2 for x in v))

    result = dict(against=against,conditions=len(rows),trials=sum(r.n for r in rows))
    omitted = []
    for i in range(BLOCKS):
        values = {r:tuple(x-y for x,y in zip(r.score('route',i),r.score(against,i))) for r in rows}
        omitted.append([mean(lambda r:values[r][k]) for k in (0,1)])
    for k,name,unit in ((0,'rmse','pp'),(1,'exceed','pct')):
        result['before_'+name+'_'+unit] = mean(lambda r:r.scores[against][k])
        result['route_'+name+'_'+unit] = mean(lambda r:r.scores['route'][k])
        result[name+'_delta_pp'] = mean(lambda r:delta(r,k))
        result[name+'_mcse_pp'] = jackknife([v[k] for v in omitted])
        result[name+'_wins'] = sum(delta(r,k)<-TOL for r in rows)
        result[name+'_losses'] = sum(delta(r,k)>TOL for r in rows)
    result['passes'] = int(max(result['rmse_delta_pp'],result['exceed_delta_pp'])<=TOL)
    for event in ('created','saved'):
        result[event] = sum(r.changes[against+'_'+event] for r in rows) if against in ('compact','full') else ''
    return result


def losses(rows):
    result = dict(conditions=len(rows))
    for k,name in enumerate(('rmse','exceed')):
        def lost(method):
            return {r for r in rows if r.scores[method][k]-r.scores['transfer'][k]>TOL}
        full,compact,route = map(lost,('full','compact','route'))
        result.update({name+'_full':len(full),name+'_compact':len(compact),name+'_route':len(route),
                       name+'_new_vs_full':len(route-full),name+'_new_vs_compact':len(route-compact),
                       name+'_resolved_vs_compact':len(compact-route)})
    return result


def subsets(rows):
    for subset in ('changed','original','stress','peaks','atan'):
        part = [r for r in rows if r.subset==subset and r.ref==9]
        if not part:
            continue
        yield subset,part
    if rows[0].sample=='replay':
        yield 'main340',[r for r in rows if r.subset=='changed']
        yield 'legacy101',[r for r in rows if r.ref==101]
    yield 'focus8',[r for r in rows if r.focus]
    yield 'two_modes',[r for r in rows if r.scenario=='two_modes']
    yield 'm2_a',[r for r in rows if r.panel==baseline.M2 and r.subset=='changed']


def detail(r):
    meta = dict(sample=r.sample,lane=r.lane,group=r.group,subset=r.subset,panel=r.panel,
                reference=r.ref,scenario=r.scenario,target_rmse_pp=r.target,seed=r.seed,trials=r.n)
    stats = dict(focus8=int(r.focus),n24=r.stops[24],n36=r.stops[36],n48=r.stops[48])
    for method in METHODS:
        stats[method+'_rmse_pp'],stats[method+'_exceed_pct'] = r.scores[method]
    for action in study.rule.ACTIONS:
        stats[action] = r.actions[action]
    return meta,dict(**meta,**stats)


def write(rows):
    check(rows)
    summary,transfer,conditions,events,causes,branches = [],[],[],[],[],[]
    batches = defaultdict(list)
    for r in rows:
        batches[r.sample,r.lane].append(r)
        meta,row = detail(r)
        conditions.append(row)
        events.extend(dict(**meta,**e) for e in r.events)
        if r.sample=='prior':
            for (action,chosen),d in sorted(r.details.items()):
                causes.append(dict(**meta,full_rule=action,route_rule=chosen,hits=d['hits'],
                                   compact_minus_full_mse_pp2=d['compact_sq']/r.n,
                                   route_minus_full_mse_pp2=d['route_sq']/r.n,
                                   compact_created=d['compact_created'],compact_saved=d['compact_saved'],
                                   route_created=d['route_created'],route_saved=d['route_saved']))
    for (sample,lane),records in batches.items():
        for subset,part in subsets(records):
            if not part:
                continue
            groups = [('macro',part)]
            if subset in ('legacy101','main340','focus8','m2_a'):
                groups = [('pooled',part)]
            else:
                groups.extend((g,[r for r in part if r.group==g]) for g in study.policy.GROUPS)
            for group,block in groups:
                if not block:
                    continue
                meta = dict(sample=sample,lane=lane,subset=subset,group=group)
                transfer.append(dict(**meta,**losses(block)))
                for against in ('full','compact','transfer','raw'):
                    summary.append(dict(**meta,**compare(block,against,group=='macro')))
                if group=='macro':
                    continue
                # Only the route-vs-full decomposition is needed for fresh runs.
                for reason in study.rule.ACTIONS:
                    d = Counter()
                    for r in block:
                        for (_,chosen),part_stats in r.details.items():
                            if chosen==reason:
                                d.update(part_stats)
                    if d['hits']:
                        branches.append(dict(**meta,action=reason,hits=d['hits'],
                            route_minus_full_sse_pp2=d['route_sq'],
                            created=d['route_created'],saved=d['route_saved']))
    if len(events)!=8 or len({r['draw'] for r in events})!=2:
        raise ValueError('고정 8개의 배정 추적 오류')
    spec = dict(freeze=study.FREEZE,hashes=study.HASHES,seeds=study.SEEDS,blocks=BLOCKS,
                evaluations=[dict(sample=s,lane=l,conditions=len(b),trials=sum(r.n for r in b))
                             for (s,l),b in batches.items()],
                atan_panels=sorted({r.panel for r in rows if r.subset=='atan'}))
    study.OUT.mkdir(parents=True,exist_ok=True)
    for name,data in (('summary',summary),('transfer',transfer),('conditions',conditions),
                      ('causes',causes),('events',events),('branches',branches)):
        (study.OUT/(name+'.csv')).write_bytes(t.csv_bytes(data))
    (study.OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')
