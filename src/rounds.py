"""CLI for the round-aware estimator and the fixed-set comparisons."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import robust_study as prior
import balanced_adjustment as rule
import round_study as study
import taltech as t

VIEWS = ('summary','causes','original','changed','prior62','new-loss','extra','fresh')


def read(name):
    def parse(v):
        if not v:
            return None
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:parse(v) for k,v in row.items()} for row in t.read_csv(study.OUT/(name+'.csv'))]


def saved(view,repeat=False,target=None):
    if view=='summary':
        return read('summary')
    sample = view if view in ('causes','extra','fresh') else 'repeat' if repeat else 'main'
    rows = []
    for r in read(sample):
        if target is not None and r['target_rmse_pp']!=target:
            continue
        if view=='causes':
            rows.append(r)
            continue
        if view in ('changed','prior62','new-loss') and r['family']=='original':
            continue
        if view=='original' and r['family']!='original':
            continue
        if view=='prior62' and not r['prior_loss']:
            continue
        mid = prior.judge(r['balanced_rmse_pp'],r['midpoint_rmse_pp'])
        if view=='new-loss' and (r['prior_loss'] or mid!='loss'):
            continue
        rows.append(dict(**r,vs_midpoint=mid,vs_robust=prior.judge(r['balanced_rmse_pp'],r['robust_rmse_pp'])))
    return rows


def show(rows,view):
    if view=='scores':
        r, = rows
        print(f"기준 {r['reference']}회 · 종료 {r['boards']}대 · 원래 평균 {r['raw_pct']:.6f}%")
        print(f"표준오차 {r['se_pp']:.6f}%p · 종료 기준 {'충족' if r['threshold_met'] else '미충족'}")
        print(r['explanation'])
        print(f"평균에서 뺀 값 {r['shift_pp']:+.6f}%p · 추정값 {r['estimate_pct']:.6f}%")
    elif view=='summary':
        print('조건별 RMSE 비교 · 평균 차이는 새 방식에서 비교 대상을 뺀 값입니다. 단위는 %p입니다.')
        print('시행     범위        비교 대상   조건    개선    동률    악화     평균 차이')
        for r in rows:
            print(f"{r['sample']:8} {r['subset']:11} {r['against']:9} {r['conditions']:5}"
                  f"   {r['wins']:4}    {r['ties']:4}    {r['losses']:4}  {r['mean_delta_pp']:+.7f}")
    elif view=='causes':
        print('기존 꼬리 보정과 중점 방식의 MSE 차이 · 단위 (%p)² · 전체 시행 수로 나눈 기여도입니다.')
        print('자료                변환          목표   꼬리만        중점만        둘 다        합계')
        for r in rows:
            values = '   '.join(f"{r[k+'_mse_pp2']:+.8f}" for k in ('tail_only','mid_only','both','loss'))
            print(f"{r['panel']:19} {r['scenario']:13} {r['target_rmse_pp']:.1f}   {values}")
    else:
        print('RMSE 단위 %p · 중점 대비 차이가 음수면 새 방식이 더 정확합니다.')
        print('자료                기준  변환             목표  무보정    중점      꼬리      첫 후보   수정안    중점 대비')
        for r in rows:
            values = '  '.join(f"{r[k+'_rmse_pp']:.6f}" for k in ('raw','midpoint','robust','round','balanced'))
            print(f"{r['panel']:19} {r['reference']:3}   {r['scenario']:16} {r['target_rmse_pp']:.1f}"
                  f"   {values}  {r['balanced_rmse_pp']-r['midpoint_rmse_pp']:+.8f}")
        if not rows:
            print('해당 조건이 없습니다.')


def main():
    p = argparse.ArgumentParser(description='회차 배정을 이용해 보정하거나 미리 계산한 비교표를 조회합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores',help='12대씩 같은 균형 배정 순서로 기록한 JSON 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view',choices=VIEWS,help='기본값은 summary입니다. prior62는 기존 열세, new-loss는 신규 열세입니다.')
    p.add_argument('--reference',choices=(9,101),type=int,help='점수 입력 시 채점 기준 회차 수')
    p.add_argument('--repeat',action='store_true',help='시드 20261219의 재검산 표를 표시합니다.')
    p.add_argument('--target-rmse',type=float,choices=correction.TARGETS,help='개별 입력의 기본값은 0.4%%p입니다.')
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    args = p.parse_args()
    single = args.scores is not None
    view = 'scores' if single else args.view or 'summary'
    if single != (args.reference is not None):
        p.error('--scores와 --reference를 함께 지정해 주세요.')
    if args.repeat and view not in ('original','changed','prior62','new-loss'):
        p.error('--repeat는 original, changed, prior62, new-loss에서 사용해 주세요.')
    if view=='summary' and args.target_rmse is not None:
        p.error('목표 선택은 개별 입력이나 상세 표에서 사용해 주세요.')
    try:
        study.verify()
        if single:
            data = sys.stdin.read() if args.scores=='-' else Path(args.scores).read_text(encoding='utf8')
            values = json.loads(data,parse_float=Decimal)
            rows = [rule.individual(values,args.reference,args.target_rmse or .4)]
        else:
            rows = saved(view,args.repeat,args.target_rmse)
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))
    if args.format=='json':
        print(json.dumps(rows,indent=2,ensure_ascii=False,allow_nan=False))
    elif args.format=='csv':
        if rows:
            sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
        else:
            print(','.join(saved('changed',args.repeat)[0]))
    else:
        show(rows,view)


if __name__=='__main__':
    main()
