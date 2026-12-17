"""Empirical coverage of the nine-position mean and intervals for a stopped observation."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import efficiency
import interval_method as ci
import interval_report as report
import interval_study as study
import residual
import taltech

PANELS = efficiency.PANELS
VIEWS = ('coverage','early','stops','fixed','selection','cost','overview')
DEFAULT = ('raw_z','residual_z','pooled','by_stop','holdout_z','transfer')
NOTE = ('같은 패널의 알려진 기준값으로 보정한 구간은 그 패널의 재배정용입니다. '
        '새 칩에서의 95% 포함률은 보장되지 않습니다.')


def read(name):
    def parse(v):
        try:
            return json.loads(v) if v else None
        except ValueError:
            return v
    return [{k:parse(v) for k,v in row.items()} for row in taltech.read_csv(study.OUT/(name+'.csv'))]


def individual(values,order,panel,target=.4):
    if panel not in PANELS:
        raise ValueError('보정표를 선택할 패널을 지정해 주세요.')
    if target not in study.TARGETS:
        raise ValueError('목표 오차를 확인해 주세요.')
    base = residual.individual(values,order,target)
    fewer = residual.individual(values,order,target,candidate='without_first_gain')
    group = study.policy.PANELS[panel]
    other = residual.individual(values,order,target,ci.TRAIN[group])
    centers = dict(raw=base['raw_pct'],residual=base['estimate_pct'],
                   reduced=fewer['estimate_pct'],holdout=other['estimate_pct'])
    n,se = base['boards'],base['se_pp']
    table = study.table(panel)
    for method,point in ci.CENTERS.items():
        value = centers[point]
        half,basis = ci.radius(method,n,se,target,table)
        yield dict(panel=panel,target=target,method=method,boards=n,unused=base['unused'],
                   threshold_met=base['threshold_met'],se_pp=se,estimate_pct=value,
                   lower_pct=value-half,upper_pct=value+half,width_pp=2*half,basis=basis,
                   training=ci.TRAIN[group] if point=='holdout' else 'XMC2015' if point!='raw' else '',
                   warning=NOTE)


def overview(rows):
    for name in ci.CENTERS:
        part = [r for r in rows if r['method']==name]
        if part:
            yield dict(method=name,conditions=len(part),
                       below=sum(r['status']=='below' for r in part),
                       compatible=sum(r['status']=='compatible' for r in part),
                       above=sum(r['status']=='above' for r in part),
                       near=sum(r['near'] for r in part),
                       min_pct=min(r['coverage_pct'] for r in part),
                       max_pct=max(r['coverage_pct'] for r in part))


def saved(a):
    if a.view=='fixed' and a.target_rmse is not None:
        raise ValueError('고정 대수의 원평균 대조군은 목표 오차를 사용하지 않습니다.')
    if a.view=='selection' and a.method:
        raise ValueError('종료 선택 비교는 원평균 정규 구간으로 고정했습니다.')
    view = {'early':'stops','overview':'coverage'}.get(a.view,a.view)
    rows = [r for r in read(view) if r['sample']==(a.sample or 'pooled')
            and (a.chip is None or r['panel']==a.chip)
            and (view=='fixed' or a.view=='overview' and a.target_rmse is None
                 or r['target']==(a.target_rmse or .4))]
    if view=='stops':
        rows = [r for r in rows if (r['stop']=='early')==(a.view=='early')]
    if a.method:
        rows = [r for r in rows if r['method']==a.method]
    elif a.view in ('coverage','early','stops') and a.format=='table':
        rows = [r for r in rows if r['method'] in DEFAULT]
    return list(overview(rows)) if a.view=='overview' else rows


def show(rows,view):
    if view=='overview':
        print('방식              조건  과소  양립  과다  허용 범위   포함률 범위(%)')
        for r in rows:
            print(f"{r['method']:16} {r['conditions']:3} {r['below']:5} {r['compatible']:5}"
                  f" {r['above']:5} {r['near']:8}     {r['min_pct']:.3f} ~ {r['max_pct']:.3f}")
        print('허용 범위는 포함률의 95% 윌슨 구간 전체가 94.5~95.5%에 드는 조건 수입니다.')
    elif view=='scores':
        first = rows[0]
        print(f"{first['panel']} · {first['boards']}대 종료 · 목표 {first['target']}%p"
              f" · 미사용 {first['unused']}대 · 표준오차 {first['se_pp']:.5f}%p")
        for r in rows:
            print(f"{r['method']:16} {r['estimate_pct']:.5f}%  [{r['lower_pct']:.5f},"
                  f" {r['upper_pct']:.5f}]%  폭 {r['width_pp']:.5f}%p  {r['basis']}")
            if r['basis']=='fallback':
                print('  이 종료 대수의 자료가 부족해 전체 폭을 썼습니다. 조건부 포함률에 주의하세요.')
    elif view=='selection':
        for r in rows:
            print(f"{r['panel']} · 목표 {r['target']}%p · 24/36/48대 {r['n24']}/{r['n36']}/{r['n48']}"
                  f" · 원평균 적응형 {r['adaptive_pct']:.3f}% · 고정 가중 {r['mix_pct']:.3f}%"
                  f" · 차이 {r['delta_pp']:+.3f}%p (표준오차 {r['paired_mcse_pp']:.3f}%p)")
    else:
        print('패널              종료/배정           방식              시행 수   포함률(%)   포함률의 95% 구간(%)    평균 폭(%p)  판정')
        for r in rows:
            when = r.get('stop',r.get('plan',r.get('boards')))
            label = {'above':'과다','below':'과소','compatible':'양립'}[r['status']]
            note = (' · 허용 범위' if r['near'] else '') + (' · 희소' if r['sparse'] else '')
            if r['fallback']:
                note += f" · 전체 폭 대체 {r['fallback']}회"
            print(f"{r['panel']:17} {str(when):19} {r['method']:14} {r['trials']:8,}"
                  f" {r['coverage_pct']:9.3f}    [{r['low_pct']:7.3f}, {r['high_pct']:7.3f}]"
                  f"    {r['width_pp']:10.5f}   {label}{note}")
    print(NOTE)


def main():
    p = argparse.ArgumentParser(description='조기 종료 후 9회 평균의 95% 구간과 경험적 포함률을 확인합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=VIEWS,default='coverage',
                      help='전체, 조기 종료, 대수별, 고정 대수, 종료 선택, 비용 선택안, 조건 요약 순입니다.')
    mode.add_argument('--scores',help='균형 배정 점수 JSON 파일 또는 표준 입력 -')
    p.add_argument('--chip',choices=PANELS,help='조회할 패널입니다. 점수 입력 시 필수입니다.')
    p.add_argument('--order',type=int,nargs=9,metavar='N',help='균형 배정의 1~9 위치 순열입니다.')
    p.add_argument('--method',choices=(*ci.CENTERS,*ci.PLAN_METHODS))
    p.add_argument('--target-rmse',type=float,choices=study.TARGETS,help='기본은 0.4%%p, overview는 전체입니다.')
    p.add_argument('--sample',choices=(*study.TESTS,'pooled'),help='기본은 두 평가 배정의 합산입니다.')
    p.add_argument('--format',choices=('json','csv','table'),default='table')
    a = p.parse_args()
    try:
        study.verify()
        for path,digest in report.LOCK.items():
            taltech.check_hash(study.boot.ROOT/path,digest)
        if a.scores is not None:
            if a.sample or not a.order or not a.chip or a.method in ci.PLAN_METHODS:
                p.error('균형 배정에 --chip과 --order를 지정하고 조회용 옵션을 제외해 주세요.')
            data = sys.stdin.read() if a.scores=='-' else Path(a.scores).read_text(encoding='utf8')
            values = json.loads(data,parse_float=Decimal)
            rows = [r for r in individual(values,a.order,a.chip,a.target_rmse or .4)
                    if not a.method or r['method']==a.method]
            a.view = 'scores'
        else:
            if a.order:
                p.error('--order는 점수 입력에만 사용할 수 있습니다.')
            rows = saved(a)
        if not rows:
            p.error('해당 조건과 구간 방식에 맞는 결과가 없습니다.')
    except (ValueError,OSError,KeyError,ArithmeticError) as exc:
        p.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False))
    elif a.format=='csv':
        sys.stdout.write(taltech.csv_bytes(rows).decode('utf8'))
    else:
        if a.view!='scores':
            scope = '전체 목표' if a.view=='overview' and a.target_rmse is None else f'목표 {a.target_rmse or .4}%p'
            print(f"{a.sample or 'pooled'} · {a.view}" + ('' if a.view=='fixed' else f' · {scope}'))
        show(rows,a.view)


if __name__=='__main__':
    main()
