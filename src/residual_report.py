"""Verify the frozen replay and report paired changes for each study arm."""
from collections import Counter, defaultdict
import json
import math
from statistics import fmean

import margin
import margin_report
import residual_study as study
from residual_study import BLOCKS, GROUPS, TOL
import taltech as t

FIELDS = margin_report.FIELDS
CANDIDATES = ('residual','without_first_gain')
SIZES = {('fresh','holdout'):740, ('fresh','fixed'):356, ('confirm','holdout'):328,
         ('confirm','fixed'):328, ('check','holdout'):328, ('check','fixed'):328,
         ('replay','fixed'):372, ('prior','fixed'):328,
         ('dev1','holdout'):356, ('dev1','fixed'):356, ('dev2','holdout'):328, ('focus','holdout'):18}
FOCUS = {
    ('RF_128x64_m4_a',9,'sd_2',.2),('RF_128x64_m4_b',9,'sd_2',.2),
    ('XMC2016',9,'sd_0.5',.5),('XMC2016',9,'sd_0.5',.4),('XMC2016',9,'sd_0.75',.5),
}
SUBSETS = (*margin_report.SUBSETS,'focus5','rf2','xmc3')
key_of = study.base.old.old.key


def validate(rows):
    if Counter((r.sample,r.lane) for r in rows)!=SIZES:
        raise ValueError('평가 조건 수가 다릅니다.')
    previous = {(r['sample'],r['lane'],r['subset'],key_of(r)):r for r in margin.read('conditions')}
    focus = set()
    for stage in ('fresh','confirm'):
        for f,n in zip(FIELDS,(2,4)):
            losses = {key for (s,l,ss,key),v in previous.items()
                      if (s,l,ss)==(stage,'holdout','changed') and v['margin_'+f]-v['shape_'+f]>TOL}
            if len(losses)!=n:
                raise ValueError('개발 열세 수를 확인해 주세요.')
            focus.update(losses)
    if focus!=FOCUS:
        raise ValueError('개발 열세 목록을 확인해 주세요.')
    keys = defaultdict(set)
    stops = {}
    for r in rows:
        key = r.subset,r.key
        part = keys[r.sample,r.lane]
        if key in part or r.n!=sum(r.stops.values()):
            raise ValueError('중복 조건 또는 종료 횟수를 확인해 주세요.')
        part.add(key)
        if stops.setdefault((r.seed,key),r.stops)!=r.stops:
            raise ValueError('같은 배정에서 종료 대수가 달라졌습니다.')
        if r.ref==101 and r.scores['residual']!=r.scores['margin']:
            raise ValueError('101회 기준이 바뀌었습니다.')
        if r.sample in ('fresh','confirm','check'):
            kind = 'main' if r.subset in ('changed','original') else r.subset
            if r.n!=20000 or r.seed!=study.SEEDS[kind if r.sample=='fresh' else r.sample]:
                raise ValueError('새 평가의 시드 또는 반복 수가 다릅니다.')
            continue
        stage = {'dev1':'fresh','dev2':'confirm'}.get(r.sample,r.sample)
        old = previous[stage,r.lane,r.subset,r.key]
        if (r.n,r.seed)!=(old['trials'],old['seed']) or any(
                r.stops[n]!=old['n'+str(n)] for n in (24,36,48)):
            raise ValueError('이전 실험의 시드, 시행 수, 종료 대수가 다릅니다.')
        for m in study.CONTROLS:
            for f,v in zip(FIELDS,r.scores[m]):
                if abs(v-old[m+'_'+f])>TOL:
                    raise ValueError((stage,r.key,m,f))
    if not (keys['prior','fixed']==keys['confirm','holdout']==keys['confirm','fixed']
            ==keys['check','holdout']==keys['check','fixed']==keys['dev2','holdout']
            < keys['fresh','fixed']==keys['dev1','fixed']
            ==keys['dev1','holdout'] < keys['fresh','holdout']):
        raise ValueError('비교 목록을 확인해 주세요.')
    if keys['fresh','holdout']!={(ss,k) for (s,l,ss,k) in previous if (s,l)==('fresh','holdout')}:
        raise ValueError('별도 변환 목록이 다릅니다.')


def focus_match(key,name):
    return key in FOCUS and (name=='focus5' or (name=='xmc3')==(key[0]=='XMC2016'))


def subsets(records):
    yield from margin_report.subsets(records)
    for name in ('focus5','rf2','xmc3'):
        part = [r for r in records if r.subset=='changed' and focus_match(r.key,name)]
        if part:
            yield name,part


def summary(rows,against,candidate):
    groups = Counter(r.group for r in rows)
    weights = {r:1/(len(groups)*groups[r.group]) for r in rows}

    def delta(i):
        total = [0.,0.]
        for r in rows:
            before = r.scores[against] if i is None else r.score(against,i)
            after = r.scores[candidate] if i is None else r.score(candidate,i)
            for k in (0,1):
                total[k] += weights[r]*(after[k]-before[k])
        return total

    pair = delta(None)
    omissions = [delta(i) for i in range(BLOCKS)]
    out = dict(candidate=candidate,against=against,conditions=len(rows),trials=sum(r.n for r in rows))
    for k,field in enumerate(FIELDS):
        name = field.split('_')[0]
        out['before_'+field] = math.fsum(r.scores[against][k]*weights[r] for r in rows)
        out['after_'+field] = math.fsum(r.scores[candidate][k]*weights[r] for r in rows)
        out[name+'_delta_pp'] = pair[k]
        avg = fmean(v[k] for v in omissions)
        out[name+'_mcse_pp'] = math.sqrt((BLOCKS-1)/BLOCKS*math.fsum((v[k]-avg)**2 for v in omissions))
        out[name+'_wins'] = sum(r.scores[against][k]-r.scores[candidate][k]>TOL for r in rows)
        out[name+'_losses'] = sum(r.scores[candidate][k]-r.scores[against][k]>TOL for r in rows)
        out[name+'_previous_losses'] = sum(r.scores['margin'][k]-r.scores[against][k]>TOL for r in rows)
    return out


def comparisons(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r.sample,r.lane].append(r)
    for (stage,lane),records in groups.items():
        for subset,part in subsets(records):
            blocks = [('macro',part)]
            if subset in ('other300','changed','two_modes','original','stress','peaks','atan','power','focus5'):
                blocks += [(g,[r for r in part if r.group==g]) for g in GROUPS]
            if subset in ('other300','changed','two_modes','original','rf2'):
                blocks += [(p,[r for r in part if r.panel==p]) for p,g in sorted(study.base.old.old.policy.PANELS.items())
                           if g=='TalTech']
            for group,items in blocks:
                if not items:
                    continue
                methods = ['margin','shape']
                if group in ('macro',*GROUPS):
                    methods.extend((*study.REMOVALS,'margin_no_trim'))
                    if lane=='fixed':
                        methods.append('transfer')
                    if subset in ('stm9','extra9','changed'):
                        methods.extend(('compact','full','route'))
                for candidate in CANDIDATES:
                    for m in methods:
                        if candidate!='residual' and (m in study.REMOVALS or m=='margin_no_trim'):
                            continue
                        yield dict(sample=stage,lane=lane,subset=subset,group=group,
                                   **summary(items,m,candidate))


def write(rows):
    validate(rows)
    # Keep the post-selection repeat last, including when run in one pass.
    rows = sorted(rows,key=lambda r:r.sample=='check')
    conditions,events = [],[]
    for r in rows:
        meta = dict(sample=r.sample,lane=r.lane,subset=r.subset,group=r.group,panel=r.panel,
                    scenario=r.scenario,target_rmse_pp=r.target,reference=r.ref,seed=r.seed,trials=r.n)
        scores = {m+'_'+f:x for m in study.METHODS for f,x in zip(FIELDS,r.scores[m])}
        conditions.append(dict(**meta,flags='+'.join(r.flags),p6=int(r.p6),
                               n24=r.stops[24],n36=r.stops[36],n48=r.stops[48],
                               **{k:r.counts[k] for k in study.rule.ACTIONS},**scores))
        for (n,why,action),d in sorted(r.detail.items()):
            errors = {'mean_'+k+'_error_pp':d[k]/d['n'] for k in ('shape','margin','residual')}
            events.append(dict(**meta,boards=n,previous=why,action=action,hits=d['n'],**errors,
                               old_mse_delta_pp2=d['old_ss']/r.n,old_high=d['old_high'],
                               old_low=d['old_low'],old_saved=d['old_saved'],
                               mse_delta_pp2=d['ss']/r.n,created=d['created'],saved=d['saved'],
                               vs_shape_created=d['vs_shape_created'],vs_shape_saved=d['vs_shape_saved']))
    spec = dict(freeze=study.FREEZE,check_freeze=study.CHECK,hashes=study.HASHES,seeds=study.SEEDS,blocks=BLOCKS,
                evaluations=[dict(sample=s,lane=l,conditions=n,
                                  trials=sum(r.n for r in rows if r.sample==s and r.lane==l))
                             for (s,l),n in SIZES.items()])
    study.OUT.mkdir(exist_ok=True,parents=True)
    for key,table in [('conditions',conditions),('events',events),('summary',list(comparisons(rows)))]:
        (study.OUT/(key+'.csv')).write_bytes(t.csv_bytes(table))
    (study.OUT/'spec.json').write_text(json.dumps(spec,indent=2)+'\n',encoding='utf8')
