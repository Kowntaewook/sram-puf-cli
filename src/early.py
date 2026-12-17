"""Inspect the 24-board study and estimate from a stopped block of scores."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import early_adjustment as rule
import early_study as study
import joint
import taltech as t

VIEWS = ('summary','original','changed','rmse17','exceed23','focus29','union38','rest302',
         'causes','losses','new-loss','all')


def read(name):
    def parse(v):
        if not v:
            return None
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:parse(v) for k,v in row.items()} for row in t.read_csv(study.OUT/(name+'.csv'))]


def saved(view,sample='main',target=None):
    if view=='summary':
        return [r for r in read('summary') if r['sample']==sample]
    if view=='causes':
        rows = read('causes')
    else:
        rows = read(sample)
        if view not in ('all','losses','new-loss'):
            rows = dict(study.subsets(sample,rows))[view]
        rows = [dict(r,**study.transition(r),
                     vs_midpoint=study.prior.outcomes(r,'early')[2],
                     vs_joint=study.prior.outcomes(r,'early','joint')[2]) for r in rows]
        if view in ('losses','new-loss'):
            include = ('new',) if view=='new-loss' else ('new','retained')
            rows = [r for r in rows if r['rmse_change'] in include or r['exceed_change'] in include]
    return [r for r in rows if target is None or r['target_rmse_pp']==target]


def show(rows,view):
    if not rows or view=='scores':
        joint.show(rows,view)
    elif view=='summary':
        print('조건별 평균입니다. 열세는 첫 번째 방식보다 두 번째 방식의 오차가 큰 조건 수입니다.')
        print('집합        비교 대상 → 후보      개수      RMSE(%p)            열세       초과율(%)          열세   둘 개선  둘 악화')
        for r in rows:
            print(f"{r['subset']:10} {r['against']:8} → {r['method']:8} {r['conditions']:4}"
                  f"   {r['reference_rmse_pp']:.6f} → {r['rmse_pp']:.6f} {r['rmse_losses']:4}"
                  f"     {r['reference_exceed_pct']:6.3f} → {r['exceed_pct']:6.3f} {r['exceed_losses']:5}"
                  f"     {r['both_win']:4}    {r['both_loss']:4}")
    elif view=='causes':
        print('기여도는 직전 방식과 중점 방식의 제곱오차 차이를 전체 시행 수로 나눈 값입니다. 단위는 (%p)²입니다.')
        print('자료                변환            목표  대수  직전 분기    건수       기여도      직전 과소/과대/해소   보완 해소/추가')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:15} {r['target_rmse_pp']:.1f}   {r['boards']:2}    "
                  f"{r['reason']:10} {r['count']:5}   {r['loss_vs_midpoint_pp2']:+.9f}"
                  f"   {r['joint_created_low']:5}/{r['joint_created_high']:5}/{r['joint_saved']:5}"
                  f"   {r['early_saved']:5}/{r['early_created']:5}")
    else:
        print('각 칸은 RMSE(%p) / 목표 오차 초과율(%)입니다. 마지막 두 열은 중점 대비 열세의 변화입니다.')
        print('자료                기준   변환             목표      중점              직전              기본값만 변경     보완              RMSE      초과율')
        for r in rows:
            values = '  '.join(f"{r[k+'_rmse_pp']:.6f}/{r[k+'_exceed_pct']:6.3f}" for k in study.METHODS)
            print(f"{r['panel']:19} {r['reference']:3}    {r['scenario']:16} {r['target_rmse_pp']:.1f}   "
                  f"{values}  {r['rmse_change']:9} {r['exceed_change']}")


def main():
    p = argparse.ArgumentParser(description='24대 종료 보정과 직전 방식의 RMSE 및 목표 오차 초과율을 비교합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores',help='12대 균형 배정 순서를 반복한 점수 JSON 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view',choices=VIEWS,help='losses는 중점 대비 열세, new-loss는 같은 시드에서 새로 생긴 열세입니다.')
    p.add_argument('--sample',choices=study.SAMPLES,help='기본값은 main입니다. 추가 시드는 check, 새 변환은 stress, 각 5만 회 비교는 precision입니다.')
    p.add_argument('--reference',type=int,choices=(9,101),help='점수 입력 시 기준 회차 수')
    p.add_argument('--order',type=int,nargs=9,metavar='N',help='설계 위치 1~9에 실제 배정한 회차 번호를 순서대로 입력합니다.')
    p.add_argument('--target-rmse',type=float,choices=correction.TARGETS,help='개별 입력 기본값은 0.4%%p입니다.')
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    args = p.parse_args()
    single = args.scores is not None
    sample = args.sample or 'main'
    view = 'scores' if single else args.view or 'summary'
    if single!=(args.reference is not None) or (args.order is not None and not single):
        p.error('--scores와 --reference를 함께 지정해 주세요. --order는 점수 입력에만 사용합니다.')
    if single and args.sample:
        p.error('--sample은 비교표에서 사용해 주세요.')
    if view=='summary' and args.target_rmse is not None:
        p.error('목표 선택은 상세 표 또는 점수 입력에서 사용해 주세요.')
    if view=='causes' and sample!='main':
        p.error('분기별 원인표는 main에만 있습니다.')
    if sample not in study.REPLAYS and view not in ('summary','all','losses','new-loss'):
        p.error('추가 변환에서는 summary, all, losses, new-loss를 선택해 주세요.')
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
