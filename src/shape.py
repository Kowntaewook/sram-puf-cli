"""CLI for matched conditional corrections and the frozen eighteen cases."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import shape_adjustment as rule
import shape_report as report
import shape_study as study
import taltech as t

VIEWS = ('summary','losses','focus','causes','conditions','repeat')


def read(view):
    def parse(v):
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:parse(v) for k,v in row.items()} for row in t.read_csv(study.OUT/(view+'.csv'))]


def saved(a):
    if a.view=='repeat':
        if a.sample or a.lane or a.group:
            raise ValueError('추가 반복은 홀드아웃 전용입니다. --subset과 --against로 조회해 주세요.')
        rows = [r for r in read('repeat') if r['against']==(a.against or 'route')
                and (not a.subset or r['subset']==a.subset)]
        if not rows:
            raise ValueError('추가 반복의 조건과 비교 기준을 확인해 주세요.')
        return rows
    sample = a.sample or ('dev' if a.view in ('focus','causes') else 'fresh')
    lane = a.lane or ('fixed' if sample=='replay' else 'holdout')
    against = a.against or ('transfer' if a.view=='losses' else 'route')
    if a.against and a.view not in ('summary','losses'):
        raise ValueError('비교 기준은 summary 또는 losses에서 선택해 주세요.')
    if a.view=='losses' and against not in ('compact','full','transfer'):
        raise ValueError('열세 변화 기준은 compact, full, transfer 중 하나입니다.')
    flagsets = ('rmse7','rate4','extra9','stm9')
    if a.view=='conditions' and a.subset in flagsets:
        if sample not in ('dev','fresh') or lane!='holdout':
            raise ValueError('고정 열세 목록은 dev 또는 fresh의 holdout에 해당합니다.')
        _,focus = study.baseline()
    if a.subset=='p6' and a.view=='conditions':
        _,p6 = study.old.baseline()
    rows = []
    for r in read(a.view):
        if sample!=r['sample'] or lane!=r['lane'] or (a.group and a.group!=r['group']):
            continue
        if a.view in ('summary','losses'):
            if against!=r['against'] or r['subset']!=(a.subset or 'other300'):
                continue
        elif a.subset=='other300':
            if r['subset']!='changed' or r['reference']!=9 or r['scenario']=='two_modes':
                continue
        elif a.subset=='two_modes':
            if r['scenario']!='two_modes':
                continue
        elif a.subset in flagsets:
            flags = (focus.get((r['subset'],study.old.key(r)),()) if a.view=='conditions'
                     else r['flags'].split('+'))
            if not (a.subset in flags or (a.subset=='stm9' and ('rmse7' in flags or 'rate4' in flags))):
                continue
        elif a.subset=='p6' and a.view=='conditions':
            if study.old.key(r) not in p6:
                continue
        elif a.subset=='main340':
            if sample!='replay' or r['subset']!='changed':
                continue
        elif a.subset=='legacy101':
            if r['reference']!=101:
                continue
        elif a.subset and (r['subset']!=a.subset or r['reference']!=9):
            continue
        rows.append(r)
    if not rows:
        raise ValueError('해당 조건이 없습니다. focus와 causes는 dev 또는 fresh의 holdout을 사용해 주세요.')
    return rows


def show(view,rows):
    r = rows[0]
    if view=='scores':
        print(f"{r['boards']}대 종료, 기존 {r['route_reason']} → {r['reason']}")
        print(f"보정 전 {r['raw_pct']:.7f}%  보정 후 {r['estimate_pct']:.7f}%")
        print(r['explanation'])
    elif view in ('summary','repeat'):
        if view=='repeat':
            print(f"추가 반복 / 조건당 10만 회 / {r['against']} → shape")
        else:
            print(f"{r['sample']} / {r['lane']} / {r['subset']}   {r['against']} → shape")
        print('구분        조건    RMSE(%p)                    목표 초과율(%)              열세(RMSE/초과율)')
        for r in rows:
            print(f"{r.get('group',r['subset']):10} {r['conditions']:4}   {r['before_rmse_pp']:.8f} → {r['shape_rmse_pp']:.8f}    "
                  f"{r['before_exceed_pct']:.6f} → {r['shape_exceed_pct']:.6f}    "
                  f"{r['rmse_losses']:3}/{r['exceed_losses']:3}")
    elif view=='losses':
        print(f"{r['sample']} / {r['lane']} / {r['subset']}   {r['against']} 대비 열세 수입니다.")
        print('집단        조건    RMSE 기존 → 개선 (신규)   초과율 기존 → 개선 (신규)')
        for r in rows:
            print(f"{r['group']:10} {r['conditions']:4}      {r['rmse_before']:3} → {r['rmse_after']:3} "
                  f"({r['rmse_new']:3})         {r['exceed_before']:3} → {r['exceed_after']:3} ({r['exceed_new']:3})")
    elif view=='focus':
        print('비교 기준과의 차이(%p)를 route → shape 순서로 보여 드립니다. 음수는 개선입니다.')
        print('패널                변환            목표    기준       RMSE 차이                          초과율 차이')
        for r in rows:
            print(f"{r['panel']:19} {r['scenario']:15} {r['target_rmse_pp']:.1f}    {r['against']:8}   "
                  f"{r['route_minus_base_rmse_pp']:+.9f} → {r['shape_minus_base_rmse_pp']:+.9f}    "
                  f"{r['route_minus_base_exceed_pct']:+.6f} → {r['shape_minus_base_exceed_pct']:+.6f}")
    else:
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))


def main():
    p = argparse.ArgumentParser(description='종료 표본의 중앙부와 양끝을 보고 보정량을 다시 확인합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=VIEWS,default='summary')
    mode.add_argument('--scores',help='배정 순서대로 기록한 점수 JSON 배열 파일 또는 표준 입력 -')
    p.add_argument('--sample',choices=('replay','prior','dev','fresh'))
    p.add_argument('--lane',choices=('fixed','holdout'))
    p.add_argument('--group',choices=(*study.GROUPS,'macro','pooled'))
    p.add_argument('--subset',choices=(*report.SUBSETS,'stm32','stm_other','xmc_peaks'))
    p.add_argument('--against',choices=('route','full','compact','transfer','raw'))
    p.add_argument('--order',type=int,nargs=9,metavar='N')
    p.add_argument('--target-rmse',type=float,choices=correction.TARGETS)
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    a = p.parse_args()
    try:
        study.verify()
        if a.scores is not None:
            if not a.order or any((a.sample,a.lane,a.group,a.subset,a.against)):
                p.error('개별 점수에는 9회 배정표 --order와 선택적 --target-rmse를 사용해 주세요.')
            data = sys.stdin.read() if a.scores=='-' else Path(a.scores).read_text(encoding='utf8')
            rows = [rule.individual(json.loads(data,parse_float=Decimal),a.target_rmse or .4,a.order)]
            a.view = 'scores'
        else:
            if a.order or a.target_rmse is not None:
                p.error('--order와 --target-rmse는 --scores와 함께 사용해 주세요.')
            rows = saved(a)
    except (ValueError,OSError,ArithmeticError) as exc:
        p.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,allow_nan=False,indent=2))
    elif a.format=='csv':
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
    else:
        show(a.view,rows)


if __name__=='__main__':
    main()
