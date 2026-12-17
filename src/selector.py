"""Inspect paired SRAM score comparisons or select a correction at the stop."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import early
import selector_adjustment as rule
import selector_study as study
import taltech as t

REPORTS = ('summary','controls','changes','panels','uncertainty')
VIEWS = REPORTS+('causes','focus','all','losses','new-loss','original','changed','loss110',
                'rf97','rate14','rf','rf-rest','p6','without-xmc','focus29','union29','rmse21',
                'rate15','regressed194','rate34','main7','stress8','stress10','modes','sd2',
                'variance','peaks')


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
        return [r for r in read(view) if r['sample']==sample
                and (not against or r['against']==against)]
    if view in ('causes','focus'):
        rows = read(view)
    else:
        against = against or 'transfer'
        rows = read(sample)
        if view not in ('all','losses','new-loss') and not (
                sample in study.P6_SAMPLES and view=='p6'):
            groups = dict(study.subsets(sample,rows))
            if view not in groups:
                raise ValueError(f'{sample} 표에는 {view} 목록이 없습니다.')
            rows = groups[view]
        details = []
        for row in rows:
            rmse,rate,_ = study.paired.outcomes(row,'selector',against)
            changes = study.transition(row,against) if against!='damping' else {}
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
        if rows and 'selected' in rows[0]:
            r = rows[0]
            print(f"보정량(%p)  transfer {r['transfer_shift_pp']:+.7f}  damping {r['damping_shift_pp']:+.7f}"
                  f"  선택 {r['selected']} ({r['selection']})")
    elif view in ('summary','panels'):
        print('비교 기준 → 자동 선택 순입니다. 열세는 비교 기준보다 오차가 큰 조건 수입니다.')
        print('집합        패널                기준        개수      RMSE(%p)                 열세     목표 초과율(%)          열세')
        for r in rows:
            print(f"{r['subset']:11} {r.get('panel','전체'):19} {r['against']:10} {r['conditions']:4}   "
                  f"{r['reference_rmse_pp']:.7f} → {r['rmse_pp']:.7f}   {r['rmse_losses']:4}   "
                  f"{r['reference_exceed_pct']:.6f} → {r['exceed_pct']:.6f}   {r['exceed_losses']:4}")
    elif view=='uncertainty':
        print('자동 선택에서 비교 기준을 뺀 평균 차이와 몬테카를로 표준오차입니다. 음수는 개선입니다.')
        print('집합        기준        개수       RMSE 차이(%p) ± 표준오차       초과율 차이(%p) ± 표준오차')
        for r in rows:
            print(f"{r['subset']:11} {r['against']:10} {r['conditions']:4}   "
                  f"{r['rmse_delta_pp']:+.8f} ± {r['rmse_mcse_pp']:.8f}    "
                  f"{r['exceed_delta_pp']:+.7f} ± {r['exceed_mcse_pp']:.7f}")
    elif view=='controls':
        print('집합         개수    transfer             damping              일괄 복귀             방향만 검사           자동 선택 (RMSE %p / 초과율 %)')
        for r in rows:
            values = '   '.join(f"{r[k+'_rmse_pp']:.7f}/{r[k+'_exceed_pct']:.6f}" for k in study.METHODS[2:])
            print(f"{r['subset']:12} {r['conditions']:4}   {values}")
    elif view=='changes':
        print('damping에서 자동 선택으로 바꾼 뒤 각 기준 대비 열세가 어떻게 달라졌는지 보여 드립니다.')
        print('집합        기준        개수     RMSE 해소/잔존/신규     초과율 해소/잔존/신규')
        for r in rows:
            values = '        '.join('/'.join(f"{r[k+'_'+a]:4}" for a in ('resolved','retained','new'))
                                     for k in ('rmse','exceed'))
            print(f"{r['subset']:11} {r['against']:10} {r['conditions']:4}   {values}")
    elif view=='causes':
        print('damping과 transfer의 MSE 차이에 대한 기여도입니다. 양수는 손실입니다.')
        print('패널                변환           목표  최종 분기   크기 변화   선택 이유   건수     기여도(%p²)   회복량(%p²)')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:14} {r['target_rmse_pp']:.1f}   {r['reason']:10} "
                  f"{r['motion']:10} {r['selection']:9} {r['count']:6}   {r['loss_pp2']:+.10f}  {r['recovered_pp2']:+.10f}")
    elif view=='focus':
        print('패널                변환           목표  주손실 단계  중앙부 재계산   분산 조절      양끝 집중(%p²)    초과 순증가/회복')
        for r in rows:
            values = '  '.join(f"{r[k+'_pp2']:+.10f}" for k in ('center','scale','peaks'))
            print(f"{r['panel']:19} {r['scenario']:14} {r['target_rmse_pp']:.1f}   {r['rmse_driver']:10} {values}   "
                  f"{r['created_low']+r['created_high']-r['rescued']:+4}/{r['net_saved']:+4}")
    else:
        print(f"각 칸은 RMSE(%p) / 목표 초과율(%)입니다. 승패는 {rows[0]['against']} 기준입니다.")
        print('패널                회차 변환            목표    transfer             damping              자동 선택              RMSE   초과율')
        for r in rows:
            values = '   '.join(f"{r[k+'_rmse_pp']:.7f}/{r[k+'_exceed_pct']:.6f}" for k in ('transfer','damping','selector'))
            print(f"{r['panel']:19} {r['reference']:3}  {r['scenario']:15} {r['target_rmse_pp']:.1f}  {values}   "
                  f"{r['rmse_outcome']:5}  {r['exceed_outcome']}")


def main():
    p = argparse.ArgumentParser(description='종료 시점의 점수로 transfer와 damping 중 하나를 고르고 결과를 비교합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--scores',help='균형 배정 순서의 점수 JSON 배열 파일 또는 표준 입력 -')
    mode.add_argument('--view',choices=VIEWS,help='조건별 판정은 기본적으로 transfer와 비교합니다.')
    p.add_argument('--against',choices=study.METHODS[:4],help='열세 판정과 요약표에서 사용할 기준입니다.')
    p.add_argument('--sample',choices=study.SAMPLES,help='추가 검증은 validation, skewcheck, rfaudit, p6audit입니다.')
    p.add_argument('--reference',type=int,choices=(9,101),help='점수 입력 시 기준 회차 수')
    p.add_argument('--order',type=int,nargs=9,metavar='N',help='설계 위치 1~9에 실제 배정한 회차 번호를 순서대로 입력합니다.')
    p.add_argument('--target-rmse',type=float,choices=correction.TARGETS,help='개별 입력 기본값은 0.4%%p입니다.')
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    args = p.parse_args()
    single = args.scores is not None
    view = 'scores' if single else args.view or 'summary'
    sample = args.sample or ('stress' if view in ('stress8','stress10') else
                             'peaks' if view in ('peaks','variance') else
                             'validation' if view=='uncertainty' else 'main')
    if single!=(args.reference is not None) or (args.order is not None and not single):
        p.error('--scores와 --reference를 함께 지정해 주세요. --order는 점수 입력에만 사용합니다.')
    if single and args.sample:
        p.error('--sample은 비교표에서 사용해 주세요.')
    if args.against and view in ('scores','controls','causes','focus'):
        p.error('이 보기에서는 --against를 사용할 수 없습니다.')
    if args.against=='damping' and view in ('changes','new-loss'):
        p.error('열세 변화는 두 방법에 공통인 transfer, early 또는 midpoint 기준을 선택해 주세요.')
    if view in REPORTS and args.target_rmse is not None:
        p.error('목표 선택은 상세 표 또는 점수 입력에서 사용해 주세요.')
    if view in ('causes','focus') and sample!='main':
        p.error('고정 원인표에는 main을 선택해 주세요.')
    if view=='uncertainty' and (sample not in study.BLOCKED or args.against not in (None,'transfer','damping')):
        p.error('블록 비교는 validation, skewcheck, rfaudit에서 transfer 또는 damping 기준으로 제공합니다.')
    if view=='panels' and args.against in ('early','midpoint'):
        p.error('패널별 표에서는 transfer 또는 damping 기준을 선택해 주세요.')
    try:
        study.verify()
        if single:
            data = sys.stdin.read() if args.scores=='-' else Path(args.scores).read_text(encoding='utf8')
            r = rule.individual(json.loads(data,parse_float=Decimal),args.reference,args.target_rmse or .4,args.order)
            if r.get('selection')=='outward':
                r['explanation'] = ('재계산에 따른 변화가 표본평균에서 양끝 중점으로 향하는 방향과 같아 '
                                    '기존 보정을 유지합니다. '+rule.damping.LABELS[r['reason']])
            rows = [r]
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
