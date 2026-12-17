"""Compare conditional intervals and compute one from a stopped balanced schedule."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
from statistics import fmean
import sys

import budget48
import compact_policy
import conditional48_method as rule
import interval_extension_method as old
import interval_study as prior
import residual
import taltech

VIEWS = ('focus','overview','coverage','early','stops','rare','cost','rare-cost',
         'tail','causes','calibration','pairs','precision')
NOTE = ('다섯 조건의 conditional과 XMC pair_rank는 같은 패널에서만 검증했습니다. '
        'impute는 STM32의 48대 사전 기록을 씁니다. 구간 중심과 기존 점추정은 다를 수 있습니다.')


def table(a):
    name = a.view.replace('-','_')
    if name=='precision':
        if a.sample:
            raise ValueError('추가 정밀도 확인은 일반 배정과 합치지 않습니다.')
        rows = [r for r in rule.read('precision') if r['sample']=='additional']
    elif name in ('tail','causes','calibration'):
        if a.method or a.sample or name=='tail' and (a.chip or a.target_rmse):
            raise ValueError('진단 또는 보정표에서 지원하지 않는 조건입니다.')
        rows = rule.read(name)
    else:
        sample = a.sample or 'pooled'
        source = dict(rare='rare_coverage',cost='cost',rare_cost='rare_cost').get(name,'coverage')
        rows = [r for r in rule.read(source) if r['sample']==sample]
        if name=='focus':
            def chosen(row,rare):
                p,t = row['panel'],row['target']
                return ((p,t) in rule.FOCUS and ((p,t)==('STM32',.2))==rare and
                        row['stop']=='early' and row['method']==(a.method or 'conditional'))
            rows = [dict(r,source='general') for r in rows if chosen(r,False)]
            rows += [dict(r,source='rare') for r in rule.read('rare_coverage')
                     if r['sample']==sample and chosen(r,True)]
        if name=='pairs':
            # Independent 8-pair draws are shared across all targets, so show once.
            if a.target_rmse:
                raise ValueError('8쌍 전체 배정은 종료 목표에 공통입니다.')
            rows = [dict(r,target='all') for r in rows if r['panel']=='XMC2016'
                    and r['method'].startswith('pair_') and r['stop']=='all' and r['target']==.4]
        if name in ('overview','coverage','early','stops'):
            keys = dict(early=('early',),stops=(24,36,48)).get(name,('all',))
            rows = [r for r in rows if r['stop'] in keys]
        if name in ('cost','rare_cost','rare') and a.stop is None:
            stop = 'all' if name=='cost' else 'early'
            rows = [r for r in rows if r['stop']==stop]
    rows = [r for r in rows if (not a.chip or r['panel']==a.chip)
            and (not a.method or r['method']==a.method)
            and (not a.target_rmse or r['target']==a.target_rmse)
            and (not a.stop or str(r.get('stop'))==a.stop)]
    if name=='overview':
        return [dict(method=m,sample=a.sample or 'pooled',conditions=len(part),
                     near=sum(r['near'] for r in part),min_pct=min(r['coverage_pct'] for r in part),
                     max_pct=max(r['coverage_pct'] for r in part))
                for m in dict.fromkeys(r['method'] for r in rows)
                if (part:=[r for r in rows if r['method']==m])]
    return rows


def check(x):
    if not isinstance(x,list) or any(type(v) not in (int,float,Decimal) or not 0<=v<=100 for v in x):
        raise ValueError('0~100 범위의 쌍별 또는 보드별 불일치율 목록을 입력하세요.')
    return list(map(float,x))


def single(name,mu,lo,hi,used):
    return dict(method=name,observations=used,estimate_pct=mu,lower_pct=lo,upper_pct=hi,
                width_pp=hi-lo,interval_center_pct=(lo+hi)/2,contains_point=bool(lo<=mu<=hi),warning=NOTE)


def stopped(p,t,order,scores,calendar=None):
    if (p,t) not in rule.FOCUS or not order:
        raise ValueError('5개 대상 조건 중 --chip, --target-rmse와 --order를 지정하세요.')
    x = check(scores)
    point = residual.individual(scores,order,t)
    n,mu = point['boards'],point['estimate_pct']
    if n!=len(scores):
        raise ValueError(f'실제 종료 대수 {n}대까지만 입력하세요.')
    if calendar is not None:
        if p!='STM32' or set(calendar)!={'prefix','remaining','early_pairs'}:
            raise ValueError('STM32의 prefix, remaining, early_pairs를 입력하세요.')
        center,lo,hi = rule.calendar(x,order,check(calendar['remaining']),check(calendar['early_pairs']))
        return [dict(single('impute',mu,lo,hi,n),verification_pct=center)]
    left,right = old.local_errors(p,t,n,prior.table(p),old.rare_table())['directional']
    rows = [single('directional',mu,mu-right,mu-left,n)]
    if n==48:
        rows.append(single('conditional',mu,mu-right,mu-left,n))
    else:
        rows.append(single('conditional',mu,*rule.limits(x,rule.calibration()[p,t,n]),n))
    return rows


def pairs(x):
    x = check(x)
    result = budget48.calculate(x,8,2,143,'t')
    return [single('pair_t',fmean(x),result['lower_pct'],result['upper_pct'],8),
            single('pair_rank',fmean(x),*rule.limits(x,rule.calibration()['XMC2016','pairs',8]),8)]


def parse_input(a):
    if a.sample or a.stop:
        raise ValueError('표본 및 종료 조건 선택은 결과 조회에만 쓰세요.')
    path = next(v for v in (a.pairs,a.scores,a.calendar) if v is not None)
    data = json.loads(sys.stdin.read() if path=='-' else Path(path).read_text(encoding='utf8'),
                      parse_float=Decimal)
    if a.pairs is not None:
        if a.order or a.target_rmse or a.chip not in (None,'XMC2016'):
            raise ValueError('XMC2016의 독립 8쌍에는 목표와 배정 순서가 필요하지 않습니다.')
        rows = pairs(data)
    elif a.calendar is not None:
        if not isinstance(data,dict):
            raise ValueError('날짜별 기록을 JSON 객체로 입력하세요.')
        rows = stopped(a.chip,a.target_rmse,a.order,data.get('prefix'),data)
    else:
        rows = stopped(a.chip,a.target_rmse,a.order,data)
    return [r for r in rows if not a.method or r['method']==a.method]

def show(rows):
    for r in rows:
        if 'event' in r:
            print(f"{r['event']:15} {r['trials']:6}건  포함률 {r['coverage_pct']:6.3f}%  "
                  f"미포함 {r['misses']}건  전체 미포함의 {r['miss_share_pct']:.3f}%")
        elif 'conditions' in r:
            print(f"{r['method']:15} {r['near']}/{r['conditions']} 통과  "
                  f"{r['min_pct']:.3f}~{r['max_pct']:.3f}%")
        elif 'estimate_pct' in r:
            print(f"{r['method']:15} 점추정 {r['estimate_pct']:.5f}%  "
                  f"구간 [{r['lower_pct']:.5f}, {r['upper_pct']:.5f}]%  폭 {r['width_pp']:.5f}%p"
                  + ('' if r['contains_point'] else ' · 기존 점추정이 구간 밖에 있습니다.'))
        else:
            label = f"{r['panel']:16} {str(r['target']):5} {str(r['stop']):5} {r.get('method',''):12}"
            if 'cal_width_pp' in r:
                print(f"{label} 절사 설정 {r['trim']}  보정 {r['cal_trials']}건  폭 {r['cal_width_pp']:.4f}%p")
            elif 'added' in r:
                print(f"{label} 최대 {r['peak']}대  {r['before_cost']:,.2f} → {r['cost']:,.2f} "
                      f"(+{r['added']:,.2f} {r['unit']})")
            else:
                extra = (f" 앞 보드 {r['front_pp']:+.4f}%p, 뒤 보드 {r['rest_pp']:+.4f}%p, "
                         f"회차 {r['position_pp']:+.4f}%p" if 'front_pp' in r else '')
                print(f"{label} {r['hits']}/{r['trials']}  {r['coverage_pct']:.3f}% "
                      f"[{r['low_pct']:.3f}, {r['high_pct']:.3f}]%  폭 {r['width_pp']:.4f}%p  "
                      f"{'통과' if r['near'] else '미달'} {r.get('source','')}{extra}")
    print(NOTE)


def main():
    p = argparse.ArgumentParser(description='48대 이내 조기 종료 구간과 추가 측정 비용을 비교합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=VIEWS,default='focus')
    mode.add_argument('--scores',help='종료까지의 보드별 점수 JSON 파일이나 -')
    mode.add_argument('--calendar',help='STM32의 prefix, remaining, early_pairs JSON 파일이나 -')
    mode.add_argument('--pairs',help='XMC2016 독립 8쌍 점수 JSON 파일이나 -')
    p.add_argument('--order',type=int,nargs=9)
    p.add_argument('--method')
    p.add_argument('--chip',choices=(*compact_policy.PANELS,'XMC2015'))
    p.add_argument('--target-rmse',type=float,choices=prior.TARGETS)
    p.add_argument('--sample',choices=('fresh','confirm','pooled'))
    p.add_argument('--stop',choices=('early','all','24','36','48'))
    p.add_argument('--format',choices=('table','json','csv'),default='table')
    a = p.parse_args()
    try:
        if any(v is not None for v in (a.scores,a.pairs,a.calendar)):
            rows = parse_input(a)
        else:
            if a.order:
                p.error('--order는 --scores 또는 --calendar와 함께 사용하세요.')
            rows = table(a)
        if not rows:
            p.error('해당 조합의 결과가 없습니다.')
    except (ArithmeticError,OSError,KeyError,ValueError) as exc:
        p.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False))
    elif a.format=='csv':
        sys.stdout.write(taltech.csv_bytes(rows).decode('utf8'))
    else:
        show(rows)


if __name__=='__main__':
    main()
