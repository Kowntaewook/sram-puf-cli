"""Read the frozen 48-board comparison or plan and score a verification sample."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import random
from statistics import fmean, stdev
import sys

import budget48_method as model
import compact_policy
import taltech

VIEWS = ('overview','coverage','early','stops','cost','rare','rare-cost','rare-check','selection')
NOTE = ('검증 평균의 구간입니다. sensitivity와 STM32 외의 reserve 결과는 사후 분석입니다. '
        'cf_288은 48대 제한을 적용하지 않은 비교군입니다.')


def read(name):
    def parse(s):
        try:
            return json.loads(s) if s else None
        except ValueError:
            return s
    return [{k:parse(v) for k,v in r.items()} for r in
            taltech.read_csv(taltech.OUT/'budget48'/(name+'.csv'))]


def pooled_cost(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r['panel'],r['target'],r['mode'],r.get('stop'),r['method'],r['unit']].append(r)
    for part in groups.values():
        if len(part)!=2 or {r['sample'] for r in part}!={'fresh','confirm'}:
            raise ValueError('비용 비교에는 두 배정이 모두 필요합니다.')
        out = dict(part[0],sample='pooled',peak=max(r['peak'] for r in part))
        count = out['cost_trials'] = sum(r['cost_trials'] for r in part)
        for k in ('before_boards','boards','before_cycles','cycles','before_cost','cost','added'):
            out[k] = math.fsum(r[k]*r['cost_trials'] for r in part)/count
        out['added_mcse'] = math.hypot(*(r['added_mcse']*r['cost_trials'] for r in part))/count
        yield out


def select(a):
    if a.view=='selection':
        if a.sample or a.chip or a.method or a.target_rmse:
            raise ValueError('selection은 전체 선택표로만 조회할 수 있습니다.')
        return read('selection')+[dict(r,design='sensitivity') for r in read('sensitivity_choice')]
    if a.view=='rare-check':
        if a.sample:
            raise ValueError('추가 확인은 단독 표본입니다. --sample을 제외하세요.')
        rows = read('rare_check')
    elif a.view=='rare-cost':
        rows = [dict(r,panel='STM32',mode='adaptive') for r in read('rare_cost')]
    elif a.view=='cost':
        rows = read('cost')+[dict(r,mode='adaptive') for r in read('sensitivity_cost')]
        rows.extend(r for r in read('transfer_cost') if r['panel']!='STM32')
    elif a.view=='rare':
        rows = read('rare')
    else:
        rows = read('coverage')+read('sensitivity')
        rows.extend(r for r in read('transfer') if r['panel']!='STM32')
        stops = {'early':('early',),'stops':(24,36,48)}.get(a.view,('all','fixed'))
        rows = [r for r in rows if r['stop'] in stops]
    sample = 'additional' if a.view=='rare-check' else a.sample or 'pooled'
    if a.view.endswith('cost') and sample=='pooled':
        rows = pooled_cost(rows)
    rows = [r for r in rows if r['sample']==sample and (not a.chip or r['panel']==a.chip)
            and (not a.method or r['method']==a.method)
            and (not a.target_rmse or r['target']==a.target_rmse)]
    if a.view!='overview':
        return rows
    groups = defaultdict(list)
    for r in rows:
        groups[r['method']].append(r)
    return [dict(sample=sample,method=m,conditions=len(part),near=sum(r['near'] for r in part),
                 min_pct=min(r['coverage_pct'] for r in part),max_pct=max(r['coverage_pct'] for r in part))
            for m,part in groups.items()]


def design(a):
    if a.total is None or a.total<48 or a.sample:
        raise ValueError('전체 모집단 크기 --total N (48 이상)을 지정하고 --sample은 제외하세요.')
    if a.method=='holdout':
        if not a.chip:
            raise ValueError('holdout은 제외할 패널 --chip이 필요합니다.')
        held = compact_policy.PANELS[a.chip]
    else:
        held = 'pooled'
    if a.method=='calendar' and a.chip not in (None,'STM32'):
        raise ValueError('고정 날짜 방식은 STM32에서만 비교했습니다.')
    if a.method!='calendar' and a.target_rmse:
        raise ValueError('검증 배정과 계산에서 목표는 calendar에만 사용합니다.')
    if a.method in ('reserve_8','reserve_12'):
        return int(a.method.split('_')[1]),2,'t'
    if a.method=='calendar':
        if a.target_rmse==.2:
            raise ValueError('0.2%p는 고정 날짜 설계가 없습니다.')
        row, = [r for r in read('selection') if r['target']==(a.target_rmse or .4)]
    elif a.method in ('shared','shared_t','holdout','sensitivity'):
        name = 'sensitivity_choice' if a.method=='sensitivity' else 'selection'
        row, = [r for r in read(name) if r['held']==held]
    else:
        raise ValueError('검증할 --method를 지정하세요. 사용 가능한 방식은 도움말에 있습니다.')
    return row['n'],row['k'],'t' if a.method=='shared_t' else row['rule']


def schedule(a,n,k):
    if a.seed is None:
        raise ValueError('기존 배정과 독립적인 --seed를 지정하세요.')
    if a.method=='calendar':
        raise ValueError('고정 설계는 기존 efficiency.py의 날짜 배정표를 그대로 사용하세요.')
    rng = random.Random(a.seed)
    slots = range(n)
    if k==2:
        slots = model.map_slots([rng.randrange(a.total) for _ in range(n)],rng.sample(range(36,48),12))
    for i,slot in enumerate(slots,1):
        yield dict(request=i,board_slot=slot+1,positions=sorted(rng.sample(range(1,10),k)))


def calculate(rows,n,k,total,rule):
    if not isinstance(rows,list) or len(rows)!=n:
        raise ValueError(f'배정 순서대로 {n}개 행을 입력하세요.')
    if k!=2:
        return model.estimate(rows,k,total,rule)
    if any(type(v) not in (int,float) or not 0<=v<=100 for v in rows) or min(rows)==max(rows):
        raise ValueError('서로 다른 값이 있는 0~100 범위의 쌍별 불일치율 목록이 필요합니다.')
    m = fmean(rows)
    half = model.T[n]*stdev(rows)/math.sqrt(n)
    return dict(pairs=n,estimate_pct=m,lower_pct=m-half,upper_pct=m+half,width_pp=2*half)


def show(rows):
    for r in rows:
        if 'conditions' in r:
            print(f"{r['method']:12} {r['near']:2}/{r['conditions']:2} 통과   "
                  f"{r['min_pct']:.3f}~{r['max_pct']:.3f}%")
        elif 'estimate_pct' in r:
            print(f"{r['method']}  {r['estimate_pct']:.5f}%  "
                  f"[{r['lower_pct']:.5f}, {r['upper_pct']:.5f}]%  폭 {r['width_pp']:.5f}%p")
        elif 'design' in r:
            print(f"{r['design']:12} {r['held']:8} {str(r['target']):4} "
                  f"{r['n']} × {r['k']} {r['rule']:2}  통과 후보 {r['passed']}개")
        else:
            label = f"{r['panel']:16} {r['target']}%p {r['method']:12} {str(r.get('stop','')):>5}"
            if 'hits' in r:
                print(f"{label}  {r['hits']}/{r['trials']}  {r['coverage_pct']:.3f}% "
                      f"[{r['low_pct']:.3f}, {r['high_pct']:.3f}]%  폭 {r['width_pp']:.4f}%p  "
                      f"{'통과' if r['near'] else '미달'}")
            if 'added' in r:
                print(f"{label}  {r.get('mode','adaptive'):8}  최대 {r['peak']}대  "
                      f"{r['before_cost']:,.2f} → {r['cost']:,.2f} (+{r['added']:,.2f} {r['unit']})")
    print(NOTE)


def main():
    p = argparse.ArgumentParser(description='기존 측정과 검증을 합쳐 최대 48대에서 비용과 포함률을 확인합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=VIEWS,default='overview')
    mode.add_argument('--schedule',action='store_true',help='무작위로 정한 48대 순서에 추가할 검증 배정표')
    mode.add_argument('--scores',help='보드별 쌍 점수 배열 또는 독립 쌍 점수 목록의 JSON 파일이나 -')
    p.add_argument('--method',help='shared, shared_t, holdout, sensitivity, calendar, reserve_8, reserve_12 또는 비용 비교용 cf_288')
    p.add_argument('--total',type=int,help='측정 전 전체 모집단의 보드 수')
    p.add_argument('--seed',type=int)
    p.add_argument('--chip',choices=compact_policy.PANELS)
    p.add_argument('--sample',choices=('fresh','confirm','pooled'))
    p.add_argument('--target-rmse',type=float,choices=(.2,.3,.4,.5))
    p.add_argument('--format',choices=('table','csv','json'),default='table')
    a = p.parse_args()
    try:
        if a.seed is not None and not a.schedule:
            p.error('--seed는 배정표에만 사용하세요.')
        if a.schedule or a.scores is not None:
            n,k,rule = design(a)
            if a.schedule:
                rows = list(schedule(a,n,k))
            else:
                data = sys.stdin.read() if a.scores=='-' else Path(a.scores).read_text(encoding='utf8')
                rows = [dict(method=a.method,rule=rule,total=a.total,**calculate(json.loads(data),n,k,a.total,rule))]
        else:
            if a.total is not None:
                p.error('--total은 배정표와 점수 계산에만 사용하세요.')
            rows = select(a)
        if not rows:
            p.error('해당 조합의 결과가 없습니다.')
    except (ArithmeticError,OSError,KeyError,ValueError) as exc:
        p.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False))
    elif a.format=='csv' or a.schedule:
        sys.stdout.write(taltech.csv_bytes(rows).decode('utf8'))
    else:
        show(rows)


if __name__=='__main__':
    main()
