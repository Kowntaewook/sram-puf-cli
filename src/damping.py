"""Review the two frozen loss sets and apply the post-stop damping rule."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import early
import damping_adjustment as rule
import damping_study as study
import taltech as t

MAIN_VIEWS = ('original','changed','rmse21','rate15','union29','focus29','regressed194','rate34','main7')
VIEWS = MAIN_VIEWS+('stress8','stress10','sd2','modes','variance','peaks','without-xmc','p6',
                    'summary','causes','controls','panels','stages','losses','new-loss','all')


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
    if view in ('summary','stages','panels'):
        return [r for r in read(view) if r['sample']==sample]
    if view=='causes':
        rows = read('causes')
    elif view=='controls':
        cases = {study.key(r):r for r in read(sample)}
        rows = []
        for control in read('controls'):
            if control['sample']==sample:
                row = cases[study.key(control)]
                rows.append(dict(control,damping_rmse_pp=row['damping_rmse_pp'],
                                 damping_exceed_pct=row['damping_exceed_pct']))
    else:
        rows = read(sample)
        if view not in ('all','losses','new-loss') and not (sample in ('p6','p6check') and view in ('without-xmc','p6')):
            rows = dict(study.subsets(sample,rows))[view]
        rows = [dict(r,against=against,**study.transition(r,against),
                     vs_midpoint=study.paired.outcomes(r,'damping')[2],
                     vs_early=study.paired.outcomes(r,'damping','early')[2],
                     vs_transfer=study.paired.outcomes(r,'damping','transfer')[2],
                     vs_evidence=study.paired.outcomes(r,'damping','evidence')[2]) for r in rows]
        if view in ('losses','new-loss'):
            include = ('new',) if view=='new-loss' else ('new','retained')
            rows = [r for r in rows if r['rmse_change'] in include or r['exceed_change'] in include]
    return [r for r in rows if target is None or r['target_rmse_pp']==target]


def show(rows,view,against):
    if not rows or view in ('scores','summary'):
        early.show(rows,view)
    elif view=='causes':
        print('기여도는 transfer와 early의 제곱오차 차이를 전체 시행 수로 나눈 값입니다. 양수가 손실입니다.')
        print('자료                변환            목표  대수  직전 분기     건수   기여도(%p²)     새 과소/과대/해소    보완 순해소')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:15} {r['target_rmse_pp']:.1f}   {r['boards']:2}    "
                  f"{r['reason']:12} {r['count']:5}   {r['loss_vs_early_pp2']:+.9f}   "
                  f"{r['created_low']:4}/{r['created_high']:4}/{r['rescued']:4}       {r['net_saved']:+5}")
    elif view=='controls':
        print('자료                변환            목표    transfer            일괄 절반           증폭 전 복귀        damping     (RMSE %p / 초과율 %)')
        for r in rows:
            vals = '  '.join(f"{r[k+'_rmse_pp']:.6f}/{r[k+'_exceed_pct']:7.4f}"
                             for k in ('transfer','half','restore','damping'))
            print(f"{r['panel']:19} {r['scenario']:15} {r['target_rmse_pp']:.1f}    {vals}")
    elif view=='panels':
        print('집합        패널                 비교 기준     개수     RMSE 변화(%p)   초과율 변화(%p)')
        for r in rows:
            print(f"{r['subset']:11} {r['panel']:20} {r['against']:10} {r['conditions']:4}    "
                  f"{r['rmse_pp']-r['reference_rmse_pp']:+.7f}       "
                  f"{r['exceed_pct']-r['reference_exceed_pct']:+.6f}")
    elif view=='stages':
        print('집합          개수      transfer            중앙부 재계산       분산 조절           양끝 집중 반영     (RMSE %p / 초과율 %)')
        for r in rows:
            vals = '  '.join(f"{r[k+'_rmse_pp']:.6f}/{r[k+'_exceed_pct']:7.4f}" for k in study.METHODS[3:])
            print(f"{r['subset']:13} {r['conditions']:4}    {vals}")
    else:
        print(f'각 칸은 RMSE(%p) / 초과율(%)입니다. 마지막 두 열은 {against} 대비 열세의 변화입니다.')
        print('자료                기준   변환             목표      중점              early             evidence          transfer          중앙부 재계산     분산 조절         damping          RMSE      초과율')
        for r in rows:
            values = '  '.join(f"{r[k+'_rmse_pp']:.6f}/{r[k+'_exceed_pct']:7.4f}" for k in study.METHODS)
            print(f"{r['panel']:19} {r['reference']:3}    {r['scenario']:16} {r['target_rmse_pp']:.1f}   "
                  f"{values}  {r['rmse_change']:9} {r['exceed_change']}")


def main():
    p = argparse.ArgumentParser(description='고분산과 양끝 집중을 반영한 보정과 기존 21개·15개 열세를 검토합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores',help='12대 균형 배정 순서를 반복한 점수 JSON 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view',choices=VIEWS,help='losses와 new-loss는 --against를 기준으로 판정합니다.')
    p.add_argument('--against',choices=('early','midpoint'),default=None,
                   help='상세 표의 열세 변화 기준입니다. 기본값은 early입니다.')
    p.add_argument('--sample',choices=study.SAMPLES,help='추가 시드는 trial과 skew, P6 검사는 p6check, 새 변환은 peaks입니다.')
    p.add_argument('--reference',type=int,choices=(9,101),help='점수 입력 시 기준 회차 수')
    p.add_argument('--order',type=int,nargs=9,metavar='N',help='설계 위치 1~9에 실제 배정한 회차 번호를 순서대로 입력합니다.')
    p.add_argument('--target-rmse',type=float,choices=correction.TARGETS,help='개별 입력 기본값은 0.4%%p입니다.')
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    args = p.parse_args()
    single = args.scores is not None
    view = 'scores' if single else args.view or 'summary'
    stress_views = ('stress8','stress10')
    sample = args.sample or ('stress' if view in stress_views else
                             'peaks' if view in ('peaks','variance') else 'main')
    if single!=(args.reference is not None) or (args.order is not None and not single):
        p.error('--scores와 --reference를 함께 지정해 주세요. --order는 점수 입력에만 사용합니다.')
    if single and args.sample:
        p.error('--sample은 비교표에서 사용해 주세요.')
    if args.against and view in ('summary','scores','stages','panels','causes','controls'):
        p.error('--against는 조건별 상세 표에서 사용해 주세요.')
    if view in ('summary','stages','panels') and args.target_rmse is not None:
        p.error('목표 선택은 상세 표 또는 점수 입력에서 사용해 주세요.')
    if view=='causes' and sample!='main':
        p.error('원인표에는 main을 선택해 주세요.')
    if view=='controls' and sample not in ('main','p6'):
        p.error('일괄 감쇠 대조군은 main 또는 p6에서 확인해 주세요.')
    if view in stress_views and sample not in study.STRESS:
        p.error('비대칭 변환은 stress, recheck, asymmetry 또는 skew를 선택해 주세요.')
    if view in MAIN_VIEWS and sample not in study.MAIN:
        p.error('기준 실행의 고정 목록에는 main 또는 trial 등 기준 시드를 선택해 주세요.')
    if view in ('peaks','variance') and sample!='peaks':
        p.error('추가 변환 목록은 --sample peaks에서 확인해 주세요.')
    if view in ('sd2','modes') and sample not in (*study.MAIN,'p6','p6check'):
        p.error('기준 변환은 main, trial 등 기준 시드 또는 p6, p6check에서 확인해 주세요.')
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
            item = saved(view if view in ('causes','controls') else 'all',sample)[0]
            print(','.join(item))
    else:
        show(rows,view,args.against or 'early')


if __name__=='__main__':
    main()
