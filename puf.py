#!/usr/bin/env python3
"""Offline measurement planning for the finite STM32 and XMC4500 panels."""
import argparse
import csv
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'src'))
import boot
import correction
import cost

CHIPS=('STM32','XMC2015','XMC2016')
NAMES={'shared':'공통','independent':'개별 무작위','balanced':'쌍 균형'}
def read(name):
    with (ROOT/'results'/name).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))

def candidates(chip, cfg, cap=144, exact=False, design='all'):
    for r in read('cost_candidates.csv'):
        if r['chip']!=chip:continue
        k=int(r['k'])
        if design!='all' and k!=9 and r['design']!=design:continue
        nr=int(r['reads'])
        if nr>cap or (exact and nr!=cap):continue
        orig=dict(chip=chip,boards=int(r['boards']),k=k,reads=nr,
                  design=r['design'],rmse_pp=float(r['rmse_pp']))
        yield cost.price(orig,cfg)

def select(chip,cfg,budget,cap=144,exact=False,design='all',top=3):
    rows=list(candidates(chip,cfg,cap,exact,design))
    ok=[r for r in rows if r['cost_krw']<=budget]
    ok.sort(key=lambda r:(r['rmse_pp'],r['cost_krw'],r['boards'],r['design']))
    return dict(chip=chip,budget_krw=budget,read_limit=cap,exact=exact,design=design,
                feasible_count=len(ok),minimum_krw=min((r['cost_krw'] for r in rows),default=None),
                solutions=ok[:top] if top else ok)
def emit_csv(rows):
    if rows:
        writer=csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
def label(r):
    return '전체 회차' if r['k']==9 else NAMES[r['design']]
def print_result(response):
    print(f"\n{response['chip']}  |  {response['budget_krw']:,}원  |  "
          f"{'정확히' if response['exact'] else '최대'} {response['read_limit']}회  |  "
          f"가능한 조합 {response['feasible_count']}개")
    if not response['solutions']:
        m=response['minimum_krw']
        print(f'예산 부족. 최소 예상 비용 {m:,}원' if m is not None else '해당 조건에서 구현 가능한 배정표가 없습니다.')
        return
    print('  순위   보드 × 회차   분석 수    RMSE (%p)       총비용(원)    배정')
    for i,r in enumerate(response['solutions'],1):
        print(f"  {i:>3}     {r['boards']:2} × {r['k']}       {r['reads']:3}     {r['rmse_pp']:9.6f}   {r['cost_krw']:13,}    {label(r)}")
    r=response['solutions'][0]
    print(f"  1위 기준  신규 {r['new_boards']}대 · 실제 판독 {r['physical_cycles']:,}회 · "
          f"가동 {r['rig_hours']:.2f}시간 · 준비 {r['reserved_days']}일분")
    print(f"  구매 {r['hardware_krw']:,.0f}원 · 판독 인건비 {r['read_labor_krw']:,.0f}원 · "
          f"준비 {r['setup_krw']:,.0f}원 · 장비·기타 {r['equipment_krw']+r['overhead_krw']:,.0f}원")
    print(f"  잔액 {response['budget_krw']-r['cost_krw']:,}원")
def compare(fmt,all_windows):
    rows=read('replication.csv')
    if not all_windows:
        rows=[r for r in rows if r['window'] in ('spread','calendar')]
    if fmt=='csv':emit_csv(rows);return
    if fmt=='json':
        for r in rows:
            for k in r:
                if k not in ('window','cohort'):r[k]=int(r[k]) if k=='N' or k.endswith('_n') else float(r[k])
        print(json.dumps(rows,ensure_ascii=False,indent=2));return
    print('144회 배정  |  보드 수 × 보드당 분석 회차  |  RMSE 단위 %p')
    for r in rows:
        print(f"\n{r['cohort']} / {r['window']}  전체 {r['N']}대  평균 불일치율 {float(r['mean_disagreement_pct']):.4f}%")
        for d in NAMES:
            n=int(r[d+'_best_n'])
            print(f"  {n:2} × {144//n}   {float(r[d+'_best_pp']):.6f}    {NAMES[d]}")
        print(f"  72 × 2 작업량 일치 비교  상대 오차 감소 {float(r['balanced_reduction_vs_cycles_pct']):+.4f}%")
    print('\nSTM32는 날짜, XMC는 재부팅 순번입니다. 자료별 9개 회차 평균을 기준으로 합니다.')

def print_bias(rows):
    print('101회 전체 평균 기준 · 첫 기록을 1번에서 2번으로 교체합니다.')
    print('자료       보드 × 회차  배정          편향(%p) 전 → 후         RMSE(%p) 전 → 후     감소율')
    for r in rows:
        print(f"{r['chip']}    {r['boards']:2} × {r['k']}     {label(r):<8}"
              f"  {r['spread_bias_pp']:+.4f} → {r['no_first_bias_pp']:+.4f}       "
              f"{r['spread_rmse_pp']:.4f} → {r['no_first_rmse_pp']:.4f}    "
              f"{r['reduction_pct']:.2f}%")


def print_replay(rows):
    names = {'fixed24':'고정 24', 'fixed36':'고정 36', 'fixed48':'고정 48',
             'se_only':'표준오차', 'adaptive':'편향 반영'}
    last = None
    for r in rows:
        if r['chip'] != last:
            last = r['chip']
            prior = '2015년 → 2016년' if last == 'XMC2016' else '2016년 → 2015년 역방향 분석'
            print(f"\n{last} · {prior} · 전체 평균 {r['reference_pct']:.4f}% · "
                  f"목표 {r['target_rmse_pp']:g}%p · {r['trials']:,}회 · 시드 {r['seed']}")
            print('첫 기록  종료 규칙    평균 대수  조기 종료  48대 미충족   편향     표준편차   RMSE    절대오차 초과   평균 비용(원)')
        first = '1번' if r['window'] == 'spread' else '2번'
        early = '-' if r['early_stop_pct'] is None else f"{r['early_stop_pct']:.1f}%"
        failed = '-' if r['cap_unmet_pct'] is None else f"{r['cap_unmet_pct']:.1f}%"
        name = names[r['policy']]
        name += ' ' * (9 - sum(1 if ch.isascii() else 2 for ch in name))
        print(f"  {first}    {name}  {r['mean_boards']:7.2f}  {early:>8}   {failed:>8}    "
              f"{r['bias_pp']:+.4f}   {r['sd_pp']:.4f}   {r['rmse_pp']:.4f}    "
              f"{r['abs_exceed_pct']:6.2f}%     {r['mean_cost_krw']:11,.0f}")
    print('\n보드당 3회 분석 · 물리적 판독 101회 · 비용은 필요한 만큼 순차 구매할 때의 추정액입니다.')
    print('48대 미충족은 마지막 48대 시점에도 종료 기준을 충족하지 못한 비율입니다. 오차 단위는 %p입니다.')
    print('종료 기준은 경험적 지표입니다. 개별 절대오차 초과율과 전체 RMSE를 함께 확인하세요.')


def run_correction(a):
    if a.scores is not None:
        if a.trials is not None or a.seed is not None:
            raise ValueError('--trials와 --seed는 모의실험에서만 사용하세요.')
        data = sys.stdin.read() if a.scores == '-' else Path(a.scores).read_text(encoding='utf-8')
        rows = [correction.individual(json.loads(data), a.reference or 101, a.target_rmse)]
    else:
        cases = [('XMC2016', 101), ('XMC2016', 9), ('STM32', 9)]
        rows = [correction.benchmark(chip, ref, a.target_rmse,
                                     10000 if a.trials is None else a.trials,
                                     boot.SEED if a.seed is None else a.seed)[0]
                for chip, ref in cases if a.chip in (None, 'ALL', chip) and a.reference in (None, ref)]
        if not rows:
            raise ValueError('STM32는 9회 기준만 지원합니다.')
    if a.format == 'json':
        print(json.dumps(rows, ensure_ascii=False, indent=2, allow_nan=False))
    elif a.format == 'csv':
        emit_csv(rows)
    elif a.scores is not None:
        r = rows[0]
        print(f"{r['reference']}회 기준 · {r['boards']}대에서 종료 · 미사용 {r['unused']}대")
        print(f"관측 평균 {r['raw_pct']:.4f}% → 최종 추정 {r['estimate_pct']:.4f}%")
        print(f"표준오차 {r['se_pp']:.4f}%p · 구간 {r['se_group']}/5 · "
              f"사분위 범위 {r['iqr_pp']:.4f}%p (과거 {r['min_iqr_pp']:.4f}~{r['max_iqr_pp']:.4f})")
        if r['reason'] not in ('se_range', 'iqr_range'):
            print(f"이 구간의 범위 안에서 과거 유효 분할 {r['eligible_splits']}개 중 "
                  f"{r['wins']}개에서 평균제곱오차가 감소했습니다.")
        print(('적용 · ' if r['applied'] else '보류 · ') + correction.LABELS[r['reason']])
        if not r['threshold_met']:
            print('48대 상한에서 종료했습니다. 표준오차가 목표를 넘었습니다.')
    else:
        print(f"XMC2015 학습 · 목표 {a.target_rmse:g}%p · {rows[0]['trials']:,}회 · RMSE 단위 %p")
        print('평가 자료   기준   평균 대수    무보정    대수별    항상 선형    자동 선택    적용률    적용 중 악화율')
        for r in rows:
            harm = r['harm_if_applied_pct']
            harm_text = '해당 없음' if harm is None else f'{harm:.2f}%'
            print(f"{r['chip']:9}  {r['reference']:3}회    {r['mean_boards']:6.2f}   "
                  f"{r['raw_rmse_pp']:.4f}    {r['by_stop_rmse_pp']:.4f}     "
                  f"{r['linear_rmse_pp']:.4f}      {r['auto_rmse_pp']:.4f}    "
                  f"{r['applied_pct']:6.2f}%    {harm_text}")
        print('같은 기준 안에서 비교하세요. 악화율은 보정한 시행 중 절대오차가 커진 비율입니다.')


def config(a):
    cfg=cost.assumptions()
    if a.config:
        changes=json.loads(a.config.read_text(encoding='utf-8'))
        if not isinstance(changes,dict) or set(changes)-set(cfg):
            raise ValueError('cost_inputs.json의 항목만 지정하세요.')
        cfg.update(changes)
    for name,key in [('owned','owned_boards'),('setup_min','setup_min'),
                     ('equipment_hour','equipment_per_hour'),('fixed','fixed_overhead')]:
        val=getattr(a,name)
        if val is not None:cfg[key]=val
    if a.staff_pct is not None:cfg['staff_fraction']=a.staff_pct/100
    if a.board_price is not None:
        cfg.update(stm_one=a.board_price,stm_five_plus=a.board_price,xmc_one=a.board_price)
    if a.hourly is not None:
        cfg['monthly_reference']=a.hourly*cfg['days_per_month']*cfg['participation']*cfg['hours_per_day']
    if a.seconds is not None:
        if a.chip=='ALL':raise ValueError('--seconds는 칩 하나에만 지정하세요.')
        cfg['stm_seconds' if a.chip=='STM32' else 'xmc_seconds']=a.seconds
    cost.validate(cfg)
    return cfg

def main():
    p=argparse.ArgumentParser(description='SRAM PUF 측정 설계와 원화 비용 비교. Python 표준 라이브러리만 사용합니다.')
    sub=p.add_subparsers(dest='cmd',required=True)
    c=sub.add_parser('compare',help='두 칩의 144회 실험 결과 비교')
    c.add_argument('--all-windows',action='store_true',help='모든 민감도 분석 구간을 포함')
    b=sub.add_parser('bias',help='XMC 첫 부팅 기록 교체 전후의 편향과 RMSE 비교')
    b.add_argument('--all-designs',action='store_true',help='기본 48대 × 3회 외에 144회 배정 방식 전체를 비교')
    aseq=sub.add_parser('adaptive',help='XMC 첫 부팅 편향을 반영한 보드 단위 조기 종료 모의실험')
    aseq.add_argument('--target-rmse',type=float,default=0.4,help='종료 기준에 쓰는 목표 RMSE (%%p, 기본 0.4)')
    aseq.add_argument('--trials',type=int,default=10000,help='연도별 모의실험 횟수 (기본 10000)')
    aseq.add_argument('--seed',type=int,default=boot.SEED,help='보드와 회차 무작위 배정 시드')
    for z in (b,aseq):
        z.add_argument('--chip',type=str.upper,choices=boot.CHIPS+('ALL',),default='ALL',help='평가 연도 (기본 ALL)')
    cor = sub.add_parser('correct', help='종료 시점의 선형 보정 적용 여부를 판단하거나 비교')
    inputs = cor.add_mutually_exclusive_group()
    inputs.add_argument('--chip', type=str.upper, choices=('XMC2016','STM32','ALL'), help='모의실험 자료')
    inputs.add_argument('--scores', help='보드별 불일치율(%%) JSON 배열 경로, 표준 입력은 -')
    cor.add_argument('--reference', type=int, choices=(9,101), help='추정할 기준 회차 수 (점수 입력 기본 101)')
    cor.add_argument('--target-rmse', type=float, choices=correction.TARGETS, default=0.4, help='종료 기준 (%%p)')
    cor.add_argument('--trials', type=int, help='자료별 모의실험 횟수 (기본 10000)')
    cor.add_argument('--seed', type=int, help='모의실험 시드')
    o=sub.add_parser('optimize',help='예산 안에서 RMSE가 작은 순서로 배정안 선택')
    for z in (c,o,b,aseq,cor):z.add_argument('--format',choices=('table','json','csv'),default='table',help='출력 형식')
    o.add_argument('--chip',type=str.upper,choices=CHIPS+('ALL',),default='STM32',help='기본 STM32. ALL은 칩별로 따로 최적화')
    o.add_argument('--budget',type=lambda x:int(x.replace(',','')),required=True,help='예산 상한 (원)')
    o.add_argument('--reads',default=144,type=int,help='분석할 판독 수 상한 2~144')
    o.add_argument('--exact',action='store_true',help='분석 수를 상한과 정확히 맞추기')
    o.add_argument('--design',choices=('all',*NAMES),default='all',help='공통, 보드별 무작위, 쌍 균형 중 선택')
    o.add_argument('--top',type=int,default=3,help='출력 개수. 0은 모두 출력')
    o.add_argument('--owned',type=int,help='이미 보유한 보드 수')
    o.add_argument('--board-price',type=float,help='구매 수량과 관계없이 적용할 대당 가격 (원)')
    o.add_argument('--hourly',type=float,help='작업자 시간당 단가 (원)')
    o.add_argument('--setup-min',type=float,help='가동일별 준비 시간 (분)')
    o.add_argument('--staff-pct',type=float,help='가동 중 작업자 투입률 0~100')
    o.add_argument('--seconds',type=float,help='실제 판독 한 번당 초')
    o.add_argument('--equipment-hour',type=float,help='장비 가동 시간당 요금 (원)')
    o.add_argument('--fixed',type=float,help='실험 전체 고정비 (원)')
    o.add_argument('--config',type=Path,help='cost_inputs.json 설정 일부를 바꾸는 JSON 경로')
    a=p.parse_args()
    if a.cmd == 'correct':
        try:
            run_correction(a)
        except (ValueError, OSError, KeyError, OverflowError) as ex:
            cor.error(str(ex))
        return 0
    if a.cmd=='compare':
        compare(a.format,a.all_windows);return 0
    if a.cmd in ('bias','adaptive'):
        chips=boot.CHIPS if a.chip=='ALL' else [a.chip]
        try:
            if a.cmd=='bias':
                rows=[r for chip in chips for r in boot.bias_rows(chip,a.all_designs)]
            else:
                rows=[r for chip in chips for r in boot.replay(chip,(a.target_rmse,),a.trials,a.seed)]
        except (OSError,ValueError,KeyError) as ex:
            p.error(str(ex))
        if a.format=='json':print(json.dumps(rows,ensure_ascii=False,indent=2))
        elif a.format=='csv':emit_csv(rows)
        elif a.cmd=='bias':print_bias(rows)
        else:print_replay(rows)
        return 0
    if a.budget<0 or not 2<=a.reads<=144 or a.top<0:
        o.error('예산과 출력 개수는 0 이상, 분석 수는 2~144로 지정하세요.')
    try:
        cfg=config(a)
        groups=CHIPS if a.chip=='ALL' else [a.chip]
        reports=[select(ch,cfg,a.budget,a.reads,a.exact,a.design,a.top) for ch in groups]
    except (TypeError,ValueError,OSError,OverflowError,ZeroDivisionError) as ex:
        o.error(str(ex))
    if a.format=='json':
        print(json.dumps(dict(assumptions=cfg,results=reports),ensure_ascii=False,indent=2))
    elif a.format=='csv':
        lines=[dict(rank=i,budget_krw=q['budget_krw'],**r) for q in reports for i,r in enumerate(q['solutions'],1)]
        emit_csv(lines)
        for q in reports:
            if not q['solutions']:print(q['chip'],'가능한 조합 없음',file=sys.stderr)
    else:
        for q in reports:print_result(q)
        print('\n총액은 원 단위 올림이며 공개 단가와 운영 가정으로 추산한 값입니다.')
        if a.chip!='STM32':print('XMC는 보드마다 물리적 판독 101회 전체를 비용에 반영합니다.')
    return 0 if any(q['solutions'] for q in reports) else 1
if __name__=='__main__':sys.exit(main())
