"""Inspect the fixed study or apply the compact rule to a single stopped sample."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import compact_policy as policy
import compact_study as study
import correction
import taltech

VIEWS = ('splits','summary','ablations','panels','conditions','grid','gaps','transfer')


def read(view):
    def parse(value):
        try:
            return json.loads(value)
        except ValueError:
            return value
    return [{k:parse(v) for k,v in row.items()}
            for row in taltech.read_csv(study.OUT/(view+'.csv'))]


def table(view,rows):
    if view=='scores':
        r = rows[0]
        print(f"{r['boards']}대에서 종료했습니다. 보정 전 {r['raw_pct']:.7f}%, "
              f"추정값 {r['estimate_pct']:.7f}%, 보정량 {r['shift_pp']:+.7f}%p")
        print(r['explanation'])
    elif view=='splits':
        print('훈련과 평가에서 여섯 규칙 대비 RMSE 차이 / 초과율 차이(%p)입니다. 음수는 개선입니다.')
        print('제외 집단   남긴 수   제거 규칙                       훈련 차이                    평가 차이')
        for r in rows:
            print(f"{r['fold']:10} {r['kept']:4}     {r['removed']:29} "
                  f"{r['train_rmse_pp']:+.8f}/{r['train_exceed_pp']:+.6f}     "
                  f"{r['test_rmse_pp']:+.8f}/{r['test_exceed_pp']:+.6f}")
        print('fixed는 XMC2015 기준을 유지한 세 집단 재배정 비교입니다.')
    elif view=='transfer':
        print('transfer 대비 열세 조건 수입니다. replay만 101회 가상 조건 12개를 포함합니다.')
        print('평가        집단        조건      RMSE 전체 → 단순화       초과율 전체 → 단순화')
        for r in rows:
            print(f"{r['lane']:10} {r['group']:10} {r['conditions']:4}       "
                  f"{r['rmse_before']:4} → {r['rmse_after']:4}              "
                  f"{r['exceed_before']:4} → {r['exceed_after']:4}")
    elif view=='gaps':
        print('제외 집단   제거 규칙   훈련/평가 발동 수        RMSE 차이(%p) 훈련 → 평가        초과율 차이(%p) 훈련 → 평가')
        for r in rows:
            print(f"{r['fold']:10} {r['removed']:9} {r['train_hits']:8}/{r['test_hits']:8}     "
                  f"{r['train_rmse_pp']:+.8f} → {r['test_rmse_pp']:+.8f}      "
                  f"{r['train_exceed_pp']:+.6f} → {r['test_exceed_pp']:+.6f}")
    elif view=='grid':
        print('제외 집단   제거 규칙                               최대 RMSE 차이   최대 초과율 차이   발동  통과  선택')
        for r in rows:
            print(f"{r['fold']:10} {r['removed']:39} {r['worst_rmse_pp']:+.8f}     "
                  f"{r['worst_exceed_pp']:+.7f}     {r['observed']}    {r['passes']}    {r['chosen']}")
    elif view=='conditions':
        print('패널                기준 변환             목표    전체 → 단순화 RMSE(%p)      전체 → 단순화 초과율(%)')
        for r in rows:
            print(f"{r['panel']:19} {r['reference']:3} {r['scenario']:16} {r['target_rmse_pp']:.1f}    "
                  f"{r['full_rmse_pp']:.7f} → {r['rmse_pp']:.7f}    "
                  f"{r['full_exceed_pct']:.5f} → {r['exceed_pct']:.5f}")
    else:
        name = dict(summary='method',ablations='removed',panels='panel')[view]
        label = dict(summary='방법',ablations='제거 규칙',panels='패널')[view]
        print(f'집단        {label}               조건    전체 → 후보 RMSE(%p)       전체 → 후보 초과율(%)       열세 수(RMSE/초과율)')
        for r in rows:
            print(f"{r['group']:10} {r[name]:19} {r['conditions']:4}    "
                  f"{r['full_rmse_pp']:.7f} → {r['rmse_pp']:.7f}     "
                  f"{r['full_exceed_pct']:.6f} → {r['exceed_pct']:.6f}      "
                  f"{r['rmse_losses']:3}/{r['exceed_losses']:3}")


def main():
    parser = argparse.ArgumentParser(description='기종별 홀드아웃과 보정 규칙 제거 결과를 비교합니다.')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=VIEWS)
    mode.add_argument('--scores',help='점수 JSON 배열 파일 또는 표준 입력 -')
    parser.add_argument('--lane',choices=('holdout','fixed','replay'))
    parser.add_argument('--group',choices=(*policy.GROUPS,'macro','pooled','fixed','all'))
    parser.add_argument('--subset',choices=('changed','original','stress','peaks','main340','legacy101'))
    parser.add_argument('--order',type=int,nargs=9,metavar='N',help='설계 위치에 배정한 실제 회차 순서')
    parser.add_argument('--target-rmse',type=float,choices=correction.TARGETS)
    parser.add_argument('--format',choices=('table','csv','json'),default='table')
    a = parser.parse_args()
    view = a.view or 'splits'
    try:
        if a.scores is not None:
            if not a.order or a.group or a.lane or a.subset:
                parser.error('개별 점수에는 9회 배정표 --order와 선택적 --target-rmse를 사용해 주세요.')
            from compact_adjustment import individual
            data = sys.stdin.read() if a.scores=='-' else Path(a.scores).read_text(encoding='utf8')
            rows = [individual(json.loads(data,parse_float=Decimal),a.target_rmse or .4,a.order)]
            view = 'scores'
        else:
            if a.order or a.target_rmse is not None:
                parser.error('--order와 --target-rmse는 --scores와 함께 사용해 주세요.')
            study.verify()
            rows = read(view)
            if view=='transfer':
                if a.subset:
                    parser.error('이 표는 주 가상 조건만 사용합니다.')
                rows = [r for r in rows if (not a.lane or r['lane']==a.lane)
                        and (not a.group or r['group']==a.group)]
            elif view in ('grid','splits','gaps'):
                if a.lane or a.subset:
                    parser.error('이 표에서는 --group으로 제외 집단 또는 fixed를 선택해 주세요.')
                rows = [r for r in rows if not a.group or r['fold']==a.group]
            else:
                rows = [r for r in rows if r['lane']==(a.lane or 'holdout')
                        and r['subset']==(a.subset or 'changed') and (not a.group or r['group']==a.group)]
            if not rows:
                parser.error('해당 조합의 결과가 없습니다.')
    except (ValueError,OSError,ArithmeticError) as exc:
        parser.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False))
    elif a.format=='csv':
        sys.stdout.write(taltech.csv_bytes(rows).decode('utf8'))
    else:
        table(view,rows)


if __name__=='__main__':
    main()
