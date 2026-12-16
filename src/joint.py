"""Inspect both endpoints and run stopped-score predictions with or without the order."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import joint_refinement as rule
import joint_study as study
import taltech as t

VIEWS = ('summary','original','changed','focus29','prior7','new22','exceed23','causes','losses','all')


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
        if view=='losses':
            rows = [r for r in rows if 'loss' in study.outcomes(r)[:2]]
        elif view!='all':
            rows = dict(study.subsets(sample,rows))[view]
        rows = [dict(r,vs_midpoint=study.outcomes(r)[2],
                     vs_balanced=study.outcomes(r,against='balanced')[2]) for r in rows]
    return [r for r in rows if target is None or r['target_rmse_pp']==target]


def show(rows,view):
    if not rows:
        print('해당 조건이 없습니다.')
    elif view=='scores':
        r, = rows
        print(f"{r['mode']} · 기준 {r['reference']}회 · 종료 {r['boards']}대 · 미사용 {r['unused']}개")
        print(f"표준오차 {r['se_pp']:.6f}%p · 종료 기준 {'충족' if r['threshold_met'] else '미충족'}")
        print(r['explanation'])
        print(f"보정 전 {r['raw_pct']:.6f}% · 추정값 {r['estimate_pct']:.6f}%")
    elif view=='summary':
        print('조건별 평균 RMSE(%p)와 초과율(%) · 각 수치는 비교 대상 → 후보 순입니다.')
        print('집합       비교 대상 → 후보       개수    RMSE                   초과율             둘 개선  한 개선  동률  상충  한 악화  둘 악화')
        for r in rows:
            print(f"{r['subset']:10} {r['against']:8} → {r['method']:8} {r['conditions']:4}"
                  f"   {r['reference_rmse_pp']:.6f} → {r['rmse_pp']:.6f}"
                  f"    {r['reference_exceed_pct']:6.3f} → {r['exceed_pct']:6.3f}"
                  f"    {r['both_win']:4}    {r['one_win']:4}    {r['tie']:4}"
                  f"  {r['mixed']:4}  {r['one_loss']:4}    {r['both_loss']:4}")
    elif view=='causes':
        print('기여도는 직전에서 중점을 뺀 제곱오차 합을 전체 시행 수로 나눈 값입니다. 단위는 (%p)²입니다.')
        print('자료                변환            목표  대수  직전 분기  건수       기여도        새 초과  해소')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:15} {r['target_rmse_pp']:.1f}   {r['boards']:2}    "
                  f"{r['reason']:8} {r['count']:5}   {r['loss_vs_midpoint_pp2']:+.9f}"
                  f"   {r['old_created_low']+r['old_created_high']:5}  {r['old_saved']:5}")
    else:
        print('각 칸은 RMSE(%p) / 초과율(%)입니다. 배정표 열의 101회 행은 기존 방식과 같습니다.')
        print('자료                기준   변환             목표      중점              직전              점수 전용         배정표')
        for r in rows:
            values = '  '.join(f"{r[k+'_rmse_pp']:.6f}/{r[k+'_exceed_pct']:6.3f}" for k in study.METHODS[1:])
            print(f"{r['panel']:19} {r['reference']:3}    {r['scenario']:16} {r['target_rmse_pp']:.1f}   {values}")


def main():
    p = argparse.ArgumentParser(description='RMSE와 목표 오차 초과율을 함께 비교합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores',help='12대 균형 배정 순서를 반복한 점수 JSON 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view',choices=VIEWS,help='기본값은 summary입니다. losses는 중점보다 한 지표라도 나쁜 조건입니다.')
    p.add_argument('--sample',choices=study.SAMPLES,help='기본값은 main입니다. 최종 추가 시드는 confirm, 새 변환은 holdout입니다.')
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
    if sample not in ('main','repeat','confirm') and view not in ('summary','all','losses'):
        p.error('추가 변환에서는 summary, all, losses를 선택해 주세요.')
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
