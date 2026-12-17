"""Compare the frozen study or estimate from a recorded balanced assignment."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import boot
import margin
import compact_policy as policy
import compact_study
import correction
import residual_adjustment as rule
import residual_report as report
import residual_study as study
import relative
import taltech as t

TRAIN = margin.TRAIN


def individual(values,order,target=.4,train='XMC2015',candidate='residual'):
    if candidate not in report.CANDIDATES:
        raise ValueError('비교할 보정 방식을 확인해 주세요.')
    slot = rule.previous.full.early.first.anchor(order)
    if slot is None or not isinstance(values,list) or len(values) not in boot.CHECKS:
        raise ValueError('배정표와 균형 배정 순서의 24·36·48개 점수가 필요합니다.')
    if target not in correction.TARGETS:
        raise ValueError('목표 RMSE를 확인해 주세요.')
    source = margin.source_for(train)
    width = source.width if source is not None else rule.previous.full.tail.history().width
    prefix = []
    def measured():
        for v in values:
            prefix.append(relative.ticks(v))
            yield prefix[-1]
    relative.observe_ticks(measured(),target)
    pred = compact_study.predict(prefix,9,target,slot,source)
    x = pred[0]
    proposals = study.base.candidates(prefix,9,slot,width,pred,target)
    _,_,shape,old = study.base.decisions(prefix,pred,proposals,target)
    shift,action = rule.decide(prefix,x,9,slot,pred[1],width,shape,old,target)
    if candidate=='without_first_gain' and action=='first_gain':
        shift,action = old
    labels = {**rule.previous.previous.LABELS,**rule.previous.LABELS,**rule.LABELS}
    return dict(mode=candidate,reference=9,train=train,target_rmse_pp=target,boards=x.boards,
                unused=len(values)-x.boards,threshold_met=x.threshold_met,raw_pct=x.mean,
                se_pp=x.se,iqr_pp=x.iqr,margin_reason=old[1],margin_shift_pp=old[0],
                reason=action,explanation=labels[action],shift_pp=shift,
                margin_pct=x.mean-old[0],estimate_pct=x.mean-shift)


def read(name):
    def number(v):
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:number(v) for k,v in r.items()} for r in t.read_csv(study.OUT/(name+'.csv'))]


def matches(r,name):
    if name in ('focus5','rf2','xmc3'):
        return r['subset']=='changed' and report.focus_match(report.key_of(r),name)
    return margin.matches(r,name)


def saved(a):
    sample = a.sample or 'fresh'
    lane = a.lane or ('holdout' if sample in ('dev1','dev2','focus') else 'fixed')
    subset = a.subset or dict(replay='main340',focus='stm9').get(sample,'changed')
    if a.view=='summary':
        rows = [r for r in read('summary') if r['sample']==sample and r['lane']==lane
                and r['subset']==subset and r['candidate']==(a.candidate or 'residual')
                and r['against']==(a.against or 'margin') and
                (r['group']==a.group if a.group else r['group'] in ('macro',*study.GROUPS))]
    else:
        if a.against or a.candidate:
            raise ValueError('조건별·동작별 표에는 두 방식이 함께 있습니다. 요약표에서 방식을 선택해 주세요.')
        rows = [r for r in read('conditions') if r['sample']==sample and r['lane']==lane
                and (not a.group or a.group in (r['panel'],r['group'],'macro')) and matches(r,subset)]
        if a.view=='events':
            def key(r):
                return (r['sample'],r['lane'],r['subset'],report.key_of(r))
            keys = {key(r) for r in rows}
            rows = [r for r in read('events') if key(r) in keys]
    if not rows:
        raise ValueError('해당 조건이나 보정 내역이 없습니다. 배정과 집단, 비교 기준을 확인해 주세요.')
    return rows


def show(rows,view):
    r = rows[0]
    if view=='scores':
        print(f"{r['train']} 기준, {r['boards']}대 종료, {r['margin_reason']} → {r['reason']}")
        print(f"기존 추정 {r['margin_pct']:.8f}% → 새 추정 {r['estimate_pct']:.8f}%")
        print(r['explanation'])
    elif view=='summary':
        print(f"{r['sample']} / {r['lane']} / {r['subset']}   {r['against']} → {r['candidate']}")
        print('집단                조건   평균 RMSE(%p)               평균 목표 초과율(%)        열세(RMSE/초과율)')
        for r in rows:
            print(f"{r['group']:19} {r['conditions']:4}  {r['before_rmse_pp']:.8f} → {r['after_rmse_pp']:.8f}    "
                  f"{r['before_exceed_pct']:.6f} → {r['after_exceed_pct']:.6f}    "
                  f"{r['rmse_losses']:3}/{r['exceed_losses']:3}")
    else:
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))


def main():
    p = argparse.ArgumentParser(description='종료 대수에 따른 보정과 규칙별 제거 효과를 비교합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=('summary','conditions','events'),default='summary')
    mode.add_argument('--scores',help='점수 JSON 배열 파일 또는 표준 입력 -')
    p.add_argument('--order',type=int,nargs=9,metavar='N')
    p.add_argument('--target-rmse',type=float,choices=correction.TARGETS)
    p.add_argument('--train',choices=TRAIN,help='개별 추정의 훈련 기준입니다. 기본은 XMC2015입니다.')
    p.add_argument('--sample',choices=sorted({s for s,_ in report.SIZES}))
    p.add_argument('--lane',choices=('fixed','holdout'))
    p.add_argument('--subset',choices=report.SUBSETS)
    p.add_argument('--group',choices=sorted({'macro',*study.GROUPS,*policy.PANELS}))
    p.add_argument('--candidate',choices=report.CANDIDATES,help='요약과 개별 추정에 쓸 방식입니다.')
    p.add_argument('--against',choices=[m for m in study.METHODS if m!='residual'])
    p.add_argument('--format',choices=('json','csv','table'),default='table')
    a = p.parse_args()
    try:
        study.verify()
        if a.scores is None:
            if a.order or a.train or a.target_rmse is not None:
                p.error('개별 추정 옵션에는 --scores가 필요합니다.')
            rows = saved(a)
        else:
            if not a.order or any((a.sample,a.lane,a.subset,a.group,a.against)):
                p.error('점수와 배정표 --order를 넣고 표 조회 옵션은 제외해 주세요.')
            data = sys.stdin.read() if a.scores=='-' else Path(a.scores).read_text(encoding='utf8')
            rows = [individual(json.loads(data,parse_float=Decimal),a.order,a.target_rmse or .4,a.train or TRAIN[0],
                               a.candidate or 'residual')]
            a.view = 'scores'
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,allow_nan=False,indent=2))
    elif a.format=='csv':
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
    else:
        show(rows,a.view)


if __name__=='__main__':
    main()
