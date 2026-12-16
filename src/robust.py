"""Run the experimental estimator or inspect the paired benchmark without re-sampling."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import robust_study as study
import tail_adjustment as tail
import taltech as t

VIEWS = ('original','repeat','variance','shape','recovery','recheck','summary')


def saved(view, target=None):
    def parse(v):
        if not v:
            return None
        try:
            return json.loads(v)
        except ValueError:
            return v
    rows = t.read_csv(t.OUT/'robust'/(view+'.csv'))
    return [{k:parse(v) for k,v in row.items()} for row in rows
            if target is None or float(row['target_rmse_pp'])==target]


def display(rows, view):
    if view == 'scores':
        r, = rows
        print(f"기준 {r['reference']}회 · 종료 {r['boards']}개 · 원래 평균 {r['raw_pct']:.6f}%")
        print(f"표준오차 {r['se_pp']:.6f}%p · 종료 기준 {'충족' if r['threshold_met'] else '미충족'}")
        print(r['explanation'])
        print(f"적용 비중 {r['weight']:.4f} · 평균에서 뺀 값 {r['shift_pp']:+.6f}%p"
              f" · 추정값 {r['estimate_pct']:.6f}%")
    elif view == 'summary':
        print('새 보정의 RMSE를 비교합니다. 전체 목표와 0.4%p 행은 중복됩니다.')
        print('실험        목표   비교 대상    조건    개선   동률   악화')
        for r in rows:
            print(f"{r['family']:11} {str(r['target']):5}  {r['against']:9}  {r['conditions']:5}"
                  f"   {r['wins']:4}  {r['ties']:4}  {r['losses']:4}")
    elif view == 'recovery':
        print('상대 편차 방식이 중점 방식보다 불리했던 원래 조건 · RMSE 단위 %p')
        print('자료                  기준  목표   중점       상대 편차  새 보정    중점 대비')
        for r in rows:
            print(f"{r['panel']:21} {r['reference']:3}  {r['target_rmse_pp']:.1f}"
                  f"   {r['midpoint_rmse_pp']:.6f}   {r['relative_rmse_pp']:.6f}"
                  f"   {r['robust_rmse_pp']:.6f}   {r['vs_midpoint']}")
    else:
        print('같은 표본의 RMSE 비교 · 단위 %p · 적용률은 새 보정 기준입니다.')
        print('자료                  기준  변환         목표  무보정    초기 자동  중점      상대 편차  새 보정    적용률')
        for r in rows:
            errors = '  '.join(f"{r[k+'_rmse_pp']:.6f}" for k in study.METHODS)
            print(f"{r['panel']:21} {r['reference']:3}  {r['scenario']:12} {r['target_rmse_pp']:.1f}"
                  f"  {errors}  {r['applied_pct']:8.4f}%")


def main():
    p = argparse.ArgumentParser(description='종료 후 꼬리 보정을 적용하거나 분포 변화 실험을 조회합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores', help='측정 순서의 JSON 점수 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view', choices=VIEWS, help='저장된 비교표를 선택합니다. 기본값은 original입니다.')
    p.add_argument('--reference', type=int, choices=(9,101), help='점수를 입력할 때 사용할 회차 기준')
    group = p.add_mutually_exclusive_group()
    group.add_argument('--target-rmse', type=float, choices=correction.TARGETS, help='기본 0.4%%p')
    group.add_argument('--all', action='store_true', help='모든 목표를 표시합니다.')
    p.add_argument('--format', choices=('table','json','csv'), default='table')
    args = p.parse_args()
    single = args.scores is not None
    if single != (args.reference is not None):
        p.error('--scores와 --reference를 함께 지정해 주세요.')
    if single and args.all:
        p.error('점수 입력 시 한 가지 목표를 선택해 주세요.')
    if args.view=='summary' and args.target_rmse is not None:
        p.error('summary는 전체 목표와 0.4%p를 함께 표시합니다.')
    view = 'scores' if single else args.view or 'original'
    try:
        study.verify()
        if single:
            data = sys.stdin.read() if args.scores=='-' else Path(args.scores).read_text(encoding='utf8')
            values = json.loads(data,parse_float=Decimal)
            rows = [tail.individual(values,args.reference,args.target_rmse or .4)]
        else:
            target = args.target_rmse
            if target is None and not args.all and view not in ('summary','recovery','recheck'):
                target = .4
            rows = saved(view,target)
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))
    if args.format=='json':
        print(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False))
    elif args.format=='csv':
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
    else:
        display(rows,view)


if __name__ == '__main__':
    main()
