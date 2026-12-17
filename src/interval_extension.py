"""Read interval checks or calculate an interval from a separate pair sample or a stopped prefix."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

import interval_extension_method as method
import interval_study as prior
import intervals
import rare_study as rare
import residual
import taltech

VIEWS = ('overview','early-summary','coverage','early','stops','diagnosis','rare','precision','cost','audit','audit-early','audit-stops')
SAMPLES = ('fresh','confirm','pooled','old_fresh','old_confirm','old_pooled','rare')
NOTE = '독립 쌍 구간은 별도 검증 평균에 적용됩니다. 같은 패널 보정은 기존 기록의 재배정에만 사용하세요.'


def read(name):
    def parse(x):
        try:
            return json.loads(x) if x else None
        except ValueError:
            return x
    return [{k:parse(x) for k,x in r.items()} for r in taltech.read_csv(method.OUT/(name+'.csv'))]


def overview(rows):
    for name in dict.fromkeys(r['method'] for r in rows):
        part = [r for r in rows if r['method']==name]
        yield dict(method=name,conditions=len(part),near=sum(r['near'] for r in part),
                   below=sum(r['status']=='below' for r in part),
                   compatible=sum(r['status']=='compatible' for r in part),
                   above=sum(r['status']=='above' for r in part),
                   min_pct=min(r['coverage_pct'] for r in part),max_pct=max(r['coverage_pct'] for r in part))


def stopped(panel,scores,order,target):
    est = residual.individual(scores,order,target)
    n,mu = est['boards'],est['estimate_pct']
    extra = method.rare_table()
    for name,(a,b) in method.local_errors(panel,target,n,prior.table(panel),extra).items():
        changed = name!='by_stop' and panel=='STM32' and (target,n) in extra
        yield dict(panel=panel,target=target,boards=n,unused=est['unused'],method=name,
                   estimate_pct=mu,lower_pct=mu-b,upper_pct=mu-a,width_pp=b-a,
                   replaced=changed,warning=NOTE)


def select(a):
    view = {'overview':'coverage','early-summary':'stops','early':'stops'}.get(a.view,a.view)
    if a.view.startswith('audit'):
        view = 'audit'
        if a.view=='audit' and (a.target_rmse is not None or a.sample=='rare'):
            raise ValueError('독립 검증 전체 결과는 목표를 공유합니다. 조건 조회에는 audit-early 또는 audit-stops를 사용하세요.')
    if view in ('cost','precision') and (a.sample or a.target_rmse is not None):
        raise ValueError('비용 및 추가 정밀도 표는 배정이나 목표 선택을 지원하지 않습니다.')
    if view in ('cost','diagnosis') and a.method:
        raise ValueError('해당 표는 방식별로 구분하지 않습니다.')
    if view!='cost' and a.size is not None:
        raise ValueError('--size는 비용 조회와 배정표에만 사용하세요.')
    target = a.target_rmse
    summary = a.view in ('overview','early-summary')
    if target is None and not summary and view not in ('cost','rare','precision','audit'):
        target = .4
    rows = [r for r in read(view)
            if (view in ('cost','precision') or r['sample']==(a.sample or 'pooled'))
            and (not a.chip or r['panel']==a.chip)
            and (not a.method or r['method']==a.method)
            and (a.size is None or r['pairs']==a.size)
            and (target is None or r['target']==target)]
    if view=='audit':
        stops = {'audit':('all',),'audit-early':('early',),'audit-stops':(24,36,48)}
        rows = [r for r in rows if r['stop'] in stops[a.view]]
    if view=='stops':
        rows = [r for r in rows if (r['stop']=='early')==(a.view!='stops')]
    return list(overview(rows)) if summary else rows


def show(rows):
    if 'conditions' in rows[0]:
        print(NOTE)
        intervals.show(rows,'overview')
        return
    for r in rows:
        if 'estimate_pct' in r:
            print(f"{r['method']:14} {r['estimate_pct']:.5f}%  [{r['lower_pct']:.5f},"
                  f" {r['upper_pct']:.5f}]%  폭 {r['width_pp']:.5f}%p")
        elif 'pairs' in r:
            print(f"{r['panel']} · {r['pairs']}쌍 · 고유 보드 {r['unique_boards']:.2f}대"
                  f" · 고유 위치 {r['unique_positions']:.2f}개 · 예상 판독 {r['readouts']:.2f}회")
        elif 'max_multiplier' in r:
            print(f"{r['panel']} · {r['target']}%p · 훈련 최대 배수 {r['max_multiplier']:.4f}"
                  f" · 평가에서 관측한 배수 {r['observed_q95']:.4f} · 편향 {r['bias_pp']:+.4f}%p")
        else:
            target = '공통' if r['target']=='all' else f"{r['target']}%p"
            print(f"{r['panel']:16} {target} {str(r['stop']):>5} {r['method']:14} "
                  f"{r['hits']}/{r['trials']}  {r['coverage_pct']:7.3f}%"
                  f"  [{r['low_pct']:.4f}, {r['high_pct']:.4f}]%  폭 {r['width_pp']:.4f}%p"
                  f"  {'통과' if r['near'] else '미달'}" + (' · 희소' if r['sparse'] else ''))
    print(rows[0].get('warning',NOTE))


def main():
    p = argparse.ArgumentParser(description='기종 홀드아웃과 희소 종료의 95% 구간을 비교합니다.')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--view',choices=VIEWS,default='overview')
    mode.add_argument('--pairs',help='종료와 독립적으로 추출한 쌍별 불일치율 JSON 파일 또는 -')
    mode.add_argument('--scores',help='기존 패널의 균형 배정 점수 JSON 파일 또는 -')
    mode.add_argument('--schedule',type=int,metavar='N',help='보드 N대에서 독립 추출하는 배정표 예시')
    p.add_argument('--order',nargs=9,type=int)
    p.add_argument('--seed',type=int)
    p.add_argument('--size',type=int,choices=method.SIZES)
    p.add_argument('--sample',choices=SAMPLES)
    p.add_argument('--chip',choices=intervals.PANELS)
    p.add_argument('--target-rmse',type=float,choices=prior.TARGETS)
    p.add_argument('--method',help='조회 방식 이름 또는 --pairs 입력에서 t, cf, adjusted 중 하나')
    p.add_argument('--format',choices=('table','json','csv'),default='table')
    a = p.parse_args()
    try:
        single = a.pairs is not None or a.scores is not None
        if (a.schedule is not None or single) and a.sample:
            p.error('--sample은 저장한 표를 조회할 때만 사용하세요.')
        if (a.schedule is None and a.seed is not None) or (a.scores is None and a.order):
            p.error('--seed는 배정표, --order는 균형 배정 점수에만 쓰세요.')
        if a.schedule is not None or a.pairs is not None:
            if a.chip or a.target_rmse is not None:
                p.error('독립 쌍 구간에는 기종이나 종료 목표를 지정하지 않습니다.')
        if a.schedule is not None:
            if a.seed is None or a.method:
                p.error('배정 예시에 --seed를 지정하고 --method는 제외하세요.')
            rows = list(method.schedule(a.schedule,a.size or method.PRIMARY,a.seed))
        elif single:
            if a.size is not None:
                p.error('표본 수는 입력에서 확인합니다.')
            path = a.pairs if a.pairs is not None else a.scores
            data = sys.stdin.read() if path=='-' else Path(path).read_text(encoding='utf8')
            if a.pairs is not None:
                rows = [method.independent(json.loads(data),a.method or 'cf')]
            else:
                if not a.chip or not a.order:
                    p.error('기존 패널의 --chip과 --order를 함께 지정하세요.')
                rare.check()
                values = json.loads(data,parse_float=Decimal)
                rows = [r for r in stopped(a.chip,values,a.order,a.target_rmse or .4)
                        if not a.method or a.method==r['method']]
        else:
            rows = select(a)
        if not rows:
            p.error('해당 조합의 결과가 없습니다.')
    except (ArithmeticError,OSError,KeyError,ValueError) as exc:
        p.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False))
    elif a.format=='csv' or a.schedule is not None:
        sys.stdout.write(taltech.csv_bytes(rows).decode('utf8'))
    else:
        if not single:
            print(a.view,a.sample or ('additional' if a.view=='precision' else '' if a.view=='cost' else 'pooled'))
        show(rows)


if __name__=='__main__':
    main()
