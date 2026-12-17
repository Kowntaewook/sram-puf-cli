"""Compare paired results and inspect the repeat and separation checks."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import early
import evidence_adjustment as rule
import evidence_study as study
import taltech as t

VIEWS = ('summary','original','changed','main7','focus29','rmse17','exceed23',
         'stress8','stress10','union15',
         'causes','losses','new-loss','all')


def read(name):
    def parse(v):
        if not v:
            return None
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:v if k=='early_created_trials' else parse(v) for k,v in row.items()} for row in t.read_csv(study.OUT/(name+'.csv'))]


def saved(view,sample='main',target=None):
    if view=='summary':
        return [r for r in read('summary') if r['sample']==sample]
    if view=='causes':
        rows = [r for r in read('causes') if r['sample']==sample]
    else:
        rows = read(sample)
        if view not in ('all','losses','new-loss'):
            rows = dict(study.subsets(sample,rows))[view]
        rows = [dict(r,**study.transition(r),
                     vs_midpoint=study.paired.outcomes(r,'evidence')[2],
                     vs_early=study.paired.outcomes(r,'evidence','early')[2]) for r in rows]
        if view in ('losses','new-loss'):
            include = ('new',) if view=='new-loss' else ('new','retained')
            rows = [r for r in rows if r['rmse_change'] in include or r['exceed_change'] in include]
    return [r for r in rows if target is None or r['target_rmse_pp']==target]


def show(rows,view):
    if not rows or view in ('scores','summary'):
        early.show(rows,view)
    elif view=='causes':
        print('기본값과 회차 보정의 제곱오차 기여도 단위는 (%p)²입니다. 양수는 손실입니다.')
        print('자료                변환            목표  대수  직전 분기    건수     기본값          회차 보정      직전 과소/과대/해소     보완 해소/추가')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:15} {r['target_rmse_pp']:.1f}   {r['boards']:2}    "
                  f"{r['reason']:12} {r['count']:5}   {r['base_loss_pp2']:+.9f}   {r['round_loss_pp2']:+.9f}"
                  f"   {r['early_low']:5}/{r['early_high']:5}/{r['early_saved']:5}"
                  f"   {r['evidence_saved']:5}/{r['evidence_created']:5}")
    else:
        print('각 칸은 RMSE(%p) / 초과율(%)입니다. 마지막 두 열은 중점 대비 열세의 변화입니다.')
        print('자료                기준   변환             목표      중점              직전              회차 이동 제외    상한만 적용       보완              RMSE      초과율')
        for r in rows:
            values = '  '.join(f"{r[k+'_rmse_pp']:.6f}/{r[k+'_exceed_pct']:6.3f}" for k in study.METHODS)
            print(f"{r['panel']:19} {r['reference']:3}    {r['scenario']:16} {r['target_rmse_pp']:.1f}   "
                  f"{values}  {r['rmse_change']:9} {r['exceed_change']}")


def main():
    p = argparse.ArgumentParser(description='반복 차이와 회차별 집단 분리에 따른 보정의 두 지표를 비교합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores',help='12대 균형 배정 순서를 반복한 점수 JSON 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view',choices=VIEWS,help='losses는 중점 대비 열세, new-loss는 같은 시드에서 새로 생긴 열세입니다.')
    p.add_argument('--sample',choices=study.SAMPLES,help='추가 시드는 replica와 recheck, 새 변환은 curve입니다.')
    p.add_argument('--reference',type=int,choices=(9,101),help='점수 입력 시 기준 회차 수')
    p.add_argument('--order',type=int,nargs=9,metavar='N',help='설계 위치 1~9에 실제 배정한 회차 번호를 순서대로 입력합니다.')
    p.add_argument('--target-rmse',type=float,choices=correction.TARGETS,help='개별 입력 기본값은 0.4%%p입니다.')
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    args = p.parse_args()
    single = args.scores is not None
    view = 'scores' if single else args.view or 'summary'
    stress_views = ('stress8','stress10','union15')
    sample = args.sample or ('stress' if view in stress_views else 'main')
    if single!=(args.reference is not None) or (args.order is not None and not single):
        p.error('--scores와 --reference를 함께 지정해 주세요. --order는 점수 입력에만 사용합니다.')
    if single and args.sample:
        p.error('--sample은 비교표에서 사용해 주세요.')
    if view=='summary' and args.target_rmse is not None:
        p.error('목표 선택은 상세 표 또는 점수 입력에서 사용해 주세요.')
    if view=='causes' and sample not in ('main','stress'):
        p.error('원인표에는 main 또는 stress를 선택해 주세요.')
    if view in stress_views and sample not in study.STRESS:
        p.error('비대칭 변환의 고정 목록에는 stress 또는 recheck를 선택해 주세요.')
    if view in ('main7','original','changed','focus29','rmse17','exceed23') and sample not in study.MAIN:
        p.error('기준 실행의 고정 목록에는 main, repeat, confirm, check, precision, replica를 선택해 주세요.')
    try:
        study.verify()
        if single:
            data = sys.stdin.read() if args.scores=='-' else Path(args.scores).read_text(encoding='utf8')
            rows = [rule.individual(json.loads(data,parse_float=Decimal),args.reference,
                                    args.target_rmse or .4,args.order)]
        else:
            rows = saved(view,sample,args.target_rmse)
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))
    if args.format=='json':
        print(json.dumps(rows,indent=2,ensure_ascii=False,allow_nan=False))
    elif args.format=='csv':
        if rows:
            sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
        else:
            item = read('causes')[0] if view=='causes' else saved('all',sample)[0]
            print(','.join(item))
    else:
        show(rows,view)


if __name__=='__main__':
    main()
