"""Read the routing study or estimate one nine-position sample."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import correction
import refine_study
import route_adjustment as rule
import route_study as study
import taltech as t

VIEWS = ('summary','transfer','events','causes','branches','conditions')
SUBSETS = ('changed','original','stress','peaks','atan','focus8','main340','legacy101','two_modes','m2_a')


def read(view):
    def parse(v):
        if not v:
            return None
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:parse(v) for k,v in row.items()} for row in t.read_csv(study.OUT/(view+'.csv'))]


def saved(a):
    view = a.view or 'summary'
    if view!='summary' and a.against:
        raise ValueError('--against는 summary 표에 사용해 주세요.')
    sample = a.sample or ('prior' if view in ('events','causes') else 'fresh')
    lane = a.lane or ('fixed' if sample=='replay' or view=='events' else 'holdout')
    result = []
    for r in read(view):
        if r['lane']!=lane or r['sample']!=sample or (a.group and r['group']!=a.group):
            continue
        if view=='summary' and r['against']!=(a.against or 'full'):
            continue
        if view in ('conditions','events','causes'):
            subset = a.subset or 'changed'
            matches = {'focus8':view=='events' or r.get('focus8')==1,
                       'two_modes':r['scenario']=='two_modes',
                       'm2_a':r['panel']==refine_study.M2 and r['subset']=='changed',
                       'legacy101':r['reference']==101,
                       'main340':sample=='replay' and r['subset']=='changed'}
            if not matches.get(subset,r['subset']==subset and r['reference']==9):
                continue
        elif r['subset']!=(a.subset or 'changed'):
            continue
        result.append(r)
    if not result:
        raise ValueError('해당 조건이 없습니다. events는 prior fixed, causes는 prior에서 조회해 주세요.')
    return result


def show(view,rows):
    if view=='scores':
        r = rows[0]
        print(f"{r['boards']}대 종료, 기존 {r['refine_reason']} → {r['reason']}")
        print(f"보정 전 {r['raw_pct']:.7f}%, 자동 선택 후 {r['estimate_pct']:.7f}%")
        print(r['explanation'])
        return
    r = rows[0]
    print(f"{r['sample']} / {r['lane']} / {r['subset']}")
    if view=='summary':
        print(f"{r['against']} → route 순서입니다. 열세는 오차가 늘어난 조건 수입니다.")
        print('집단        조건       RMSE(%p)                    목표 초과율(%)               열세(RMSE/초과율)')
        for r in rows:
            print(f"{r['group']:10} {r['conditions']:4}    {r['before_rmse_pp']:.8f} → {r['route_rmse_pp']:.8f}     "
                  f"{r['before_exceed_pct']:.6f} → {r['route_exceed_pct']:.6f}       "
                  f"{r['rmse_losses']:3}/{r['exceed_losses']:3}")
    elif view=='transfer':
        print('transfer 대비 열세 수입니다. 전체 6규칙 → 이전 단순화 → 자동 선택 순서입니다.')
        print('집단        조건      RMSE                목표 초과율')
        for r in rows:
            print(f"{r['group']:10} {r['conditions']:4}   {r['rmse_full']:3} → {r['rmse_compact']:3} → {r['rmse_route']:3}"
                  f"      {r['exceed_full']:3} → {r['exceed_compact']:3} → {r['exceed_route']:3}")
    elif view=='events':
        print('변환         목표    배정(0부터)   양끝 개수   전체 / 단순화 / 자동 선택의 부호 있는 오차(%p)')
        for r in rows:
            print(f"{r['scenario']:12} {r['target_rmse_pp']:.1f}    {r['draw']:7}        {r['edge']:2}        "
                  f"{r['full_error_pp']:+.8f} / {r['compact_error_pp']:+.8f} / {r['route_error_pp']:+.8f}")
    else:
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))


def main():
    parser = argparse.ArgumentParser(description='측정 종료 시점의 점수로 보정 방식을 선택합니다.')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=VIEWS)
    mode.add_argument('--scores',help='점수 JSON 배열 파일 또는 표준 입력 -')
    parser.add_argument('--sample',choices=('replay','prior','fresh'))
    parser.add_argument('--lane',choices=('fixed','holdout'))
    parser.add_argument('--group',choices=(*study.policy.GROUPS,'macro','pooled'))
    parser.add_argument('--subset',choices=SUBSETS)
    parser.add_argument('--against',choices=('full','compact','transfer','raw'))
    parser.add_argument('--order',type=int,nargs=9,metavar='N')
    parser.add_argument('--target-rmse',type=float,choices=correction.TARGETS)
    parser.add_argument('--format',choices=('table','csv','json'),default='table')
    a = parser.parse_args()
    view = a.view or 'summary'
    try:
        study.verify()
        if a.scores is not None:
            if not a.order or any((a.sample,a.lane,a.group,a.subset,a.against)):
                parser.error('개별 점수에는 9회 배정표 --order와 선택적 --target-rmse를 사용해 주세요.')
            data = sys.stdin.read() if a.scores=='-' else Path(a.scores).read_text(encoding='utf8')
            rows = [rule.individual(json.loads(data,parse_float=Decimal),a.target_rmse or .4,a.order)]
            view = 'scores'
        else:
            if a.order or a.target_rmse is not None:
                parser.error('--order와 --target-rmse는 --scores와 함께 사용해 주세요.')
            rows = saved(a)
    except (ValueError,OSError,ArithmeticError) as exc:
        parser.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,allow_nan=False,indent=2))
    elif a.format=='csv':
        sys.stdout.write(t.csv_bytes(rows).decode('utf8'))
    else:
        show(view,rows)


if __name__=='__main__':
    main()
