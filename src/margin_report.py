"""Check the previous release before reporting paired, group-weighted comparisons."""
from collections import Counter, defaultdict
import json
import math
from statistics import fmean

import margin_study as study
from margin_study import BLOCKS, GROUPS, METHODS, TOL
import shape
import taltech as t

FIELDS = ('rmse_pp','exceed_pct')
SIZES = {('fresh','holdout'):740, ('fresh','fixed'):356, ('confirm','holdout'):328,
         ('replay','fixed'):372, ('prior','fixed'):328, ('dev','fixed'):356,
         ('dev','holdout'):360, ('focus','holdout'):18, ('repeat','holdout'):4}
SUBSETS = ('changed','other300','two_modes','original','stress','atan','peaks','power',
           'main340','legacy101','p6','stm9','extra9','xmc05','xmc_tanh')
ACTIONS = study.rule.ACTIONS
COUNTS = ('rounds_keep','weak_center','tail','upper','central',*study.rule.previous.ACTIONS,*ACTIONS)


def validate(rows):
    if Counter((r.sample,r.lane) for r in rows)!=SIZES:
        raise ValueError('평가 조건 수가 다릅니다.')
    previous = {(r['sample'],r['lane'],r['subset'],study.old.old.key(r)):r
                for r in shape.read('conditions')}
    repeat = {(r['panel'],r['scenario'],r['target_rmse_pp']):r
              for r in shape.read('repeat_conditions')}
    keys = defaultdict(set)
    stops = {}
    for r in rows:
        key = r.subset,r.key
        part = keys[r.sample,r.lane]
        if key in part or r.n!=sum(r.stops.values()):
            raise ValueError('중복 조건 또는 종료 횟수를 확인해 주세요.')
        part.add(key)
        if stops.setdefault((r.seed,key),r.stops)!=r.stops:
            raise ValueError('두 방식의 종료 대수가 다릅니다.')
        if r.ref==101 and r.scores['margin']!=r.scores['shape']:
            raise ValueError('101회 기준이 바뀌었습니다.')
        if r.sample in ('fresh','confirm'):
            if r.n!=20000 or r.seed not in study.SEEDS.values():
                raise ValueError('새 평가의 시드 또는 반복 수가 다릅니다.')
            continue
        if r.sample=='repeat':
            old = repeat[r.panel,r.scenario,r.target]
            methods = ('full','compact','route','shape')
        else:
            stage = {'dev':'fresh','focus':'dev'}.get(r.sample,r.sample)
            old = previous[stage,r.lane,r.subset,r.key]
            if any(r.stops[n]!=old['n'+str(n)] for n in (24,36,48)):
                raise ValueError('이전 실험의 종료 대수와 다릅니다.')
            methods = study.old.METHODS
        if (r.n,r.seed)!=(old['trials'],old['seed']):
            raise ValueError('재현 대상 시드 또는 시행 수가 다릅니다.')
        for m in methods:
            for k,v in zip(FIELDS,r.scores[m]):
                if abs(v-old[m+'_'+k])>TOL:
                    raise ValueError((stage if r.sample!='repeat' else 'repeat',r.key,m,k))
    if not (keys['prior','fixed']==keys['confirm','holdout'] < keys['fresh','fixed']
            ==keys['dev','fixed'] < keys['fresh','holdout']):
        raise ValueError('새 배정의 비교 목록을 확인해 주세요.')
    if not keys['focus','holdout']<=keys['fresh','holdout']:
        raise ValueError('기존 18개 조건이 빠졌습니다.')


def subsets(records):
    for name in SUBSETS:
        if name=='other300':
            part = [r for r in records if r.ref==9 and r.subset=='changed' and r.scenario!='two_modes']
        elif name=='two_modes':
            part = [r for r in records if r.scenario=='two_modes' and r.ref==9]
        elif name=='main340':
            part = [r for r in records if r.sample=='replay' and r.subset=='changed']
        elif name=='legacy101':
            part = [r for r in records if r.ref==101]
        elif name=='p6':
            part = [r for r in records if r.p6]
        elif name in ('stm9','extra9'):
            part = [r for r in records if r.flags and (name=='extra9')==('extra9' in r.flags)]
        elif name in ('xmc05','xmc_tanh'):
            sc = 'two_modes' if name=='xmc05' else 's1.75_tanh4'
            part = [r for r in records if r.panel=='XMC2016' and r.scenario==sc and r.target==.5]
        else:
            part = [r for r in records if r.ref==9 and r.subset==name]
        if part:
            yield name,part

def summary(rows,against):
    groups = Counter(r.group for r in rows)
    weights = {r:1/(len(groups)*groups[r.group]) for r in rows}

    def delta(i):
        total = [0.,0.]
        for r in rows:
            before = r.scores[against] if i is None else r.score(against,i)
            after = r.scores['margin'] if i is None else r.score('margin',i)
            for k in (0,1):
                total[k] += weights[r]*(after[k]-before[k])
        return total

    pair = delta(None)
    omissions = [delta(i) for i in range(BLOCKS)]
    out = dict(against=against,conditions=len(rows),trials=sum(r.n for r in rows))
    for k,field in enumerate(FIELDS):
        name = field.split('_')[0]
        out['before_'+field] = math.fsum(r.scores[against][k]*weights[r] for r in rows)
        out['margin_'+field] = math.fsum(r.scores['margin'][k]*weights[r] for r in rows)
        out[name+'_delta_pp'] = pair[k]
        avg = fmean(v[k] for v in omissions)
        out[name+'_mcse_pp'] = math.sqrt((BLOCKS-1)/BLOCKS*math.fsum((v[k]-avg)**2 for v in omissions))
        out[name+'_wins'] = sum(r.scores[against][k]-r.scores['margin'][k]>TOL for r in rows)
        out[name+'_losses'] = sum(r.scores['margin'][k]-r.scores[against][k]>TOL for r in rows)
        out[name+'_previous_losses'] = sum(r.scores['shape'][k]-r.scores[against][k]>TOL for r in rows)
    return out


def comparisons(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r.sample,r.lane].append(r)
    for (stage,lane),records in groups.items():
        for subset,part in subsets(records):
            blocks = [('macro',part)]
            if subset in ('other300','changed','two_modes','original','stress','peaks','atan','power'):
                blocks += [(g,[r for r in part if r.group==g]) for g in GROUPS]
            if subset in ('other300','changed','two_modes','original'):
                blocks += [(p,[r for r in part if r.panel==p]) for p,g in sorted(study.old.old.policy.PANELS.items())
                           if g=='TalTech']
            for group,items in blocks:
                if not items:
                    continue
                methods = ['shape']
                if group in ('macro',*GROUPS):
                    methods.extend(('full','route','raw'))
                    if lane=='fixed' or subset=='p6':
                        methods.append('transfer')
                    if subset in ('stm9','extra9'):
                        methods.append('compact')
                    if subset in ('xmc05','xmc_tanh','two_modes','peaks'):
                        methods.append('no_restore')
                for m in methods:
                    yield dict(sample=stage,lane=lane,subset=subset,group=group,**summary(items,m))


def write(rows):
    validate(rows)
    conditions,events = [],[]
    for r in rows:
        meta = dict(sample=r.sample,lane=r.lane,subset=r.subset,group=r.group,panel=r.panel,
                    scenario=r.scenario,target_rmse_pp=r.target,reference=r.ref,seed=r.seed,trials=r.n)
        scores = {m+'_'+f:x for m in METHODS for f,x in zip(FIELDS,r.scores[m])}
        conditions.append(dict(**meta,flags='+'.join(r.flags),p6=int(r.p6),
                               n24=r.stops[24],n36=r.stops[36],n48=r.stops[48],
                               **{k:r.counts[k] for k in COUNTS},**scores))
        for (name,n),d in sorted(r.detail.items()):
            created = d['restore_upper']+d['restore_lower']
            events.append(dict(**meta,action=name,boards=n,hits=d['n'],
                               mean_shape_error_pp=d['before']/d['n'],mean_margin_error_pp=d['after']/d['n'],
                               mse_delta_pp2=d['ss']/r.n,created=d['created'],saved=d['saved'],
                               restore_move_pp=d['restore_move']/d['n'],
                               restore_upper=d['restore_upper'],restore_lower=d['restore_lower'],
                               restore_saved=d['restore_saved'],
                               crossed_route_pp=d['cross_route']/created if created else '',
                               crossed_shape_pp=d['cross_shape']/created if created else ''))
    spec = dict(freeze=study.FREEZE,hashes=study.HASHES,seeds=study.SEEDS,blocks=BLOCKS,
                evaluations=[dict(sample=s,lane=l,conditions=n,
                                  trials=sum(r.n for r in rows if r.sample==s and r.lane==l))
                             for (s,l),n in SIZES.items()])
    study.OUT.mkdir(exist_ok=True,parents=True)
    for key,table in [('conditions',conditions),('events',events),('summary',list(comparisons(rows)))]:
        (study.OUT/(key+'.csv')).write_bytes(t.csv_bytes(table))
    (study.OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')
