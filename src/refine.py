"""Compare old and refined shifts or apply them to one stopped sample."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import early
import refine_adjustment as rule
import refine_study as study
import taltech as t

REPORTS = ('summary','changes','panels','uncertainty')
VIEWS = REPORTS+('causes','focus','pooled','all','losses','new-loss','original','changed','rmse18',
                'rate5','union21','m2_a','m2-1.5','m2-2','m2-high','m2-rest','rf','rf97',
                'rf-rest','loss110','p6','without-xmc','focus29','union29','modes','sd2')


def read(name):
    def parse(v):
        if not v:
            return None
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:parse(v) for k,v in row.items()} for row in t.read_csv(study.OUT/(name+'.csv'))]


def saved(view,sample='main',target=None,against=None):
    if view in REPORTS:
        return [r for r in read(view) if r['sample']==sample and (not against or r['against']==against)]
    if view=='pooled':
        rows = read(view)
    elif view in ('causes','focus'):
        rows = [r for r in read(view) if r['sample']==sample]
    else:
        against = against or ('damping' if view.startswith('m2') else 'transfer')
        rows = read(sample)
        if view not in ('all','losses','new-loss') and not (
                (sample in study.P6_SAMPLES and view=='p6') or (sample in study.RF_SAMPLES and view=='rf')):
            groups = dict(study.subsets(sample,rows))
            if view not in groups:
                raise ValueError(f'{sample} 표에는 {view} 목록이 없습니다.')
            rows = groups[view]
        details = []
        for row in rows:
            rmse,rate,_ = study.paired.outcomes(row,'refine',against)
            changes = study.transition(row,against) if against!='selector' else {}
            if view=='losses' and 'loss' not in (rmse,rate):
                continue
            if view=='new-loss' and 'new' not in changes.values():
                continue
            details.append(dict(row,against=against,rmse_outcome=rmse,exceed_outcome=rate,**changes))
        rows = details
    return [r for r in rows if target is None or r['target_rmse_pp']==target]


def show(rows,view):
    if not rows or view=='scores':
        early.show(rows,view)
        if rows and 'selector_shift_pp' in rows[0]:
            r = rows[0]
            print(f"보정량(%p)  selector {r['selector_shift_pp']:+.7f}  refine {r['shift_pp']:+.7f}  {r['reason']}")
    elif view in ('summary','panels'):
        print('비교 기준 → 추가 조정 순입니다. 열세는 비교 기준보다 오차가 큰 조건 수입니다.')
        print('집합        패널                기준        개수      RMSE(%p)                 열세     목표 초과율(%)          열세')
        for r in rows:
            print(f"{r['subset']:11} {r.get('panel','전체'):19} {r['against']:10} {r['conditions']:4}   "
                  f"{r['reference_rmse_pp']:.7f} → {r['rmse_pp']:.7f}   {r['rmse_losses']:4}   "
                  f"{r['reference_exceed_pct']:.6f} → {r['exceed_pct']:.6f}   {r['exceed_losses']:4}")
    elif view=='uncertainty':
        print('후보에서 기준을 뺀 차이와 몬테카를로 표준오차입니다. 음수는 개선입니다.')
        print('집합        기준 → 후보               개수    RMSE 차이(%p) ± 표준오차     초과율 차이(%p) ± 표준오차     초과 건수 차이 ± 표준오차')
        for r in rows:
            print(f"{r['subset']:11} {r['against']:9} → {r['method']:9} {r['conditions']:4}    "
                  f"{r['rmse_delta_pp']:+.8f} ± {r['rmse_mcse_pp']:.8f}   "
                  f"{r['exceed_delta_pp']:+.7f} ± {r['exceed_mcse_pp']:.7f}   "
                  f"{r['net_events']:+6} ± {r['mcse_events']:.2f}")
    elif view=='changes':
        print('selector에서 refine으로 바꾼 뒤 각 기준 대비 열세가 어떻게 달라졌는지 보여 드립니다.')
        print('집합        기준        개수     RMSE 해소/잔존/신규     초과율 해소/잔존/신규')
        for r in rows:
            values = '        '.join('/'.join(f"{r[k+'_'+a]:4}" for a in ('resolved','retained','new'))
                                     for k in ('rmse','exceed'))
            print(f"{r['subset']:11} {r['against']:10} {r['conditions']:4}   {values}")
    elif view=='causes':
        print(f"{rows[0]['against']} 대비 selector의 MSE 손실과 추가 조정으로 줄인 양입니다. 단위는 (%p)²입니다.")
        print('패널                변환           목표  최종 분기  기존 선택  추정 이동   조정       건수       손실           회복       초과 신규/해소   조정 신규/해소')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:14} {r['target_rmse_pp']:.1f}   {r['branch']:9} "
                  f"{r['selection']:9} {r['motion']:8} {r['reason']:9} {r['count']:6}  "
                  f"{r['loss_pp2']:+.10f}  {r['gain_pp2']:+.10f}   "
                  f"{r['created_low']+r['created_high']:5}/{r['saved']:5}    {r['new']:5}/{r['removed']:5}")
    elif view=='pooled':
        print('사후 반복에서 기존 보정(transfer), 분산 조절(damping), 직전 선택(selector) 대비 추가 조정의 차이입니다.')
        print('패널                변환           목표    비교 기준    RMSE 차이(%p)    초과 건수 차이 ± 표준오차')
        for r in rows:
            for m in study.TRACKED[:-1]:
                print(f"{r['panel']:19} {r['scenario']:14} {r['target_rmse_pp']:.1f}     {m:10} "
                      f"{r[m+'_rmse_delta_pp']:+.9f}    {r[m+'_net_events']:+7} ± {r[m+'_mcse_events']:.2f}")
    elif view=='focus':
        print(f"{rows[0]['against']} 대비 조정 전후의 차이입니다. 양수는 손실입니다.")
        print('패널                변환           목표  MSE 주원인   초과 주원인      MSE 변화(%p²)                 초과 건수 변화')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:14} {r['target_rmse_pp']:.1f}   "
                  f"{r['mse_driver']:11} {r['rate_driver']:11}   "
                  f"{r['before_mse_pp2']:+.10f} → {r['after_mse_pp2']:+.10f}   "
                  f"{r['before_net']:+5} → {r['after_net']:+5}")
    else:
        base = rows[0]['against']
        methods = ('selector','refine') if base=='selector' else (base,'selector','refine')
        print(f"각 칸은 RMSE(%p) / 목표 초과율(%)입니다. 승패는 {base} 기준입니다.")
        print('패널                회차 변환            목표    '+'  '.join(f"{m:18}" for m in methods)+'  RMSE  초과율')
        for r in rows:
            values = '   '.join(f"{r[k+'_rmse_pp']:.7f}/{r[k+'_exceed_pct']:.6f}" for k in methods)
            print(f"{r['panel']:19} {r['reference']:3}  {r['scenario']:15} {r['target_rmse_pp']:.1f}  {values}   "
                  f"{r['rmse_outcome']:5}  {r['exceed_outcome']}")


def main():
    p = argparse.ArgumentParser(description='종료 후 첫 회차 순위와 분포를 보고 선택한 보정량을 조정합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores',help='균형 배정 순서의 점수 JSON 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view',choices=VIEWS,help='m2 계열은 damping, 다른 상세 표는 transfer와 비교합니다.')
    p.add_argument('--against',choices=study.METHODS[:-1],help='승패 또는 비교표의 기준입니다.')
    p.add_argument('--sample',choices=study.SAMPLES,help='신규 검증은 fresh, skew, rfcheck, p6check입니다.')
    p.add_argument('--reference',type=int,choices=(9,101),help='점수 입력 시 기준 회차 수')
    p.add_argument('--order',type=int,nargs=9,metavar='N',help='설계 위치 1~9에 실제 배정한 회차 번호를 순서대로 입력합니다.')
    p.add_argument('--target-rmse',type=float,choices=correction.TARGETS,help='개별 입력 기본값은 0.4%%p입니다.')
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    args = p.parse_args()
    single = args.scores is not None
    view = 'scores' if single else args.view or 'summary'
    sample = args.sample or ('rfaudit' if view.startswith('m2') or view=='uncertainty' else 'main')
    if single!=(args.reference is not None) or (args.order is not None and not single):
        p.error('--scores와 --reference를 함께 지정해 주세요. --order는 점수 입력에만 사용합니다.')
    if (single or view=='pooled') and args.sample:
        p.error('이 보기에서는 --sample을 사용할 수 없습니다.')
    if args.against and view in ('scores','causes','focus','pooled'):
        p.error('이 보기에서는 --against를 사용할 수 없습니다.')
    if args.against=='selector' and view in ('changes','new-loss'):
        p.error('열세 변화에는 두 방법에 공통인 비교 기준이 필요합니다.')
    if view in REPORTS and args.target_rmse is not None:
        p.error('목표 선택은 상세 표 또는 점수 입력에서 사용해 주세요.')
    if view in ('causes','focus') and sample not in ('main',*study.RF_SAMPLES):
        p.error('원인표는 main, rfaudit, rfcheck에서 제공합니다.')
    if view=='uncertainty' and sample not in study.BLOCKED:
        p.error('동일한 시행 수로 블록 검증한 fresh 또는 rfcheck 등을 선택해 주세요.')
    if view in ('uncertainty','panels') and args.against in ('early','midpoint'):
        p.error('이 표에서는 transfer, damping, selector 기준을 선택해 주세요.')
    try:
        study.verify()
        if single:
            data = sys.stdin.read() if args.scores=='-' else Path(args.scores).read_text(encoding='utf8')
            rows = [rule.individual(json.loads(data,parse_float=Decimal),args.reference,
                                    args.target_rmse or .4,args.order)]
        else:
            rows = saved(view,sample,args.target_rmse,args.against)
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))
    if args.format=='json':
        print(json.dumps(rows,indent=2,ensure_ascii=False,allow_nan=False))
    elif args.format=='csv':
        if rows:
            sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
        else:
            template = saved(view if view in ('causes','focus') else 'all',sample,against=args.against)[0]
            print(','.join(template))
    else:
        show(rows,view)


if __name__=='__main__':
    main()
