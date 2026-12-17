"""Compare stopped estimates across panels, with and without XMC2016."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import early
import transfer_adjustment as rule
import transfer_study as study
import taltech as t

VIEWS = ('summary','original','changed','main7','focus29','rmse17','exceed23',
         'stress8','stress10','union15',
         'without-xmc','regressed194','rate34','causes','panels','weights','losses','new-loss','all')


def read(name):
    def parse(v):
        if not v:
            return None
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:parse(v) for k,v in row.items()} for row in t.read_csv(study.OUT/(name+'.csv'))]


def saved(view,sample='main',target=None,against='early'):
    if view in ('summary','weights','panels'):
        return [r for r in read(view) if r['sample']==sample]
    if view=='causes':
        rows = read('causes')
    else:
        rows = read(sample)
        if view not in ('all','losses','new-loss') and not (sample=='p6' and view=='without-xmc'):
            rows = dict(study.subsets(sample,rows))[view]
        rows = [dict(r,against=against,**study.transition(r,against),
                     vs_midpoint=study.paired.outcomes(r,'transfer')[2],
                     vs_early=study.paired.outcomes(r,'transfer','early')[2],
                     vs_evidence=study.paired.outcomes(r,'transfer','evidence')[2]) for r in rows]
        if view in ('losses','new-loss'):
            include = ('new',) if view=='new-loss' else ('new','retained')
            rows = [r for r in rows if r['rmse_change'] in include or r['exceed_change'] in include]
    return [r for r in rows if target is None or r['target_rmse_pp']==target]


def show(rows,view,against):
    if not rows or view in ('scores','summary'):
        early.show(rows,view)
    elif view=='causes':
        print('기여도는 evidence와 early의 제곱오차 차이를 전체 시행 수로 나눈 값입니다. 양수는 손실입니다.')
        print('자료                변환            목표   분기           건수   기여도(%p²)    초과 순증가   해당 분기의 보완 후 순감소')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:15} {r['target_rmse_pp']:.1f}    "
                  f"{r['reason']:12} {r['count']:5}   {r['loss_vs_early_pp2']:+.9f}  "
                  f"{r['extra_exceedances']:+6}        {r['net_saved']:+6}")
    elif view=='panels':
        print('집합        패널                 비교 기준     개수     RMSE 변화(%p)   초과율 변화(%p)')
        for r in rows:
            print(f"{r['subset']:11} {r['panel']:20} {r['against']:10} {r['conditions']:4}    "
                  f"{r['rmse_pp']-r['reference_rmse_pp']:+.7f}       "
                  f"{r['exceed_pct']-r['reference_exceed_pct']:+.6f}")
    elif view=='weights':
        print('집합          가중 방식                개수      early             evidence           transfer   (RMSE %p / 초과율 %)')
        for r in rows:
            vals = '  '.join(f"{r[k+'_rmse_pp']:.6f}/{r[k+'_exceed_pct']:7.4f}"
                             for k in ('early','evidence','transfer'))
            print(f"{r['subset']:13} {r['weighting']:23} {r['conditions']:4}    {vals}")
    else:
        print(f'각 칸은 RMSE(%p) / 초과율(%)입니다. 마지막 두 열은 {against} 대비 열세의 변화입니다.')
        print('자료                기준   변환             목표      중점              early             evidence          기본값만 변경     회차만 변경       transfer          RMSE      초과율')
        for r in rows:
            values = '  '.join(f"{r[k+'_rmse_pp']:.6f}/{r[k+'_exceed_pct']:6.3f}" for k in study.METHODS)
            print(f"{r['panel']:19} {r['reference']:3}    {r['scenario']:16} {r['target_rmse_pp']:.1f}   "
                  f"{values}  {r['rmse_change']:9} {r['exceed_change']}")


def main():
    p = argparse.ArgumentParser(description='XMC2016을 제외한 결과와 194개 열세의 변화를 비교합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores',help='12대 균형 배정 순서를 반복한 점수 JSON 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view',choices=VIEWS,help='losses와 new-loss는 --against를 기준으로 판정합니다.')
    p.add_argument('--against',choices=('early','midpoint'),default=None,
                   help='상세 표의 열세 변화 기준입니다. 기본값은 early입니다.')
    p.add_argument('--sample',choices=study.SAMPLES,help='추가 시드는 replay와 asymmetry, 새 변환은 radial, P6 후속 검사는 p6입니다.')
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
    if args.against and view in ('summary','scores','weights','panels','causes'):
        p.error('--against는 조건별 상세 표에서 사용해 주세요.')
    if view in ('summary','weights','panels') and args.target_rmse is not None:
        p.error('목표 선택은 상세 표 또는 점수 입력에서 사용해 주세요.')
    if view=='causes' and sample!='main':
        p.error('원인표에는 main을 선택해 주세요.')
    if view in stress_views and sample not in study.STRESS:
        p.error('비대칭 변환의 고정 목록에는 stress, recheck 또는 asymmetry를 선택해 주세요.')
    if view in ('regressed194','rate34','main7','original','changed','focus29','rmse17','exceed23') and sample not in study.MAIN:
        p.error('기준 실행의 고정 목록에는 main, repeat, confirm, check, precision, replica, replay를 선택해 주세요.')
    try:
        study.verify()
        if single:
            data = sys.stdin.read() if args.scores=='-' else Path(args.scores).read_text(encoding='utf8')
            rows = [rule.individual(json.loads(data,parse_float=Decimal),args.reference,
                                    args.target_rmse or .4,args.order)]
        else:
            rows = saved(view,sample,args.target_rmse,args.against or 'early')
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
        show(rows,view,args.against or 'early')


if __name__=='__main__':
    main()
