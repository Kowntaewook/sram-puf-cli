"""Compare paired cost/accuracy checks and generate an anonymous measurement schedule."""
import argparse
import json
import math
import random
from statistics import fmean
import sys

import boot
import compact_policy
import efficiency_plan as plan
import efficiency_study as study
import taltech

P6 = 'SRAM_1024x32_m16'
PANELS = tuple(compact_policy.PANELS)


def read(name):
    def parse(v):
        if not v:
            return None
        try:
            return json.loads(v)
        except ValueError:
            return v
    return [{k:parse(v) for k,v in row.items()} for row in taltech.read_csv(plan.OUT/(name+'.csv'))]


def decisions():
    """Keep the preselected plan only if all four paired checks pass twice."""
    rows = read('validation')
    detail = read('accuracy')
    metrics = {(r['sample'],r['panel'],r['target'],r['scenario'],r['plan'],r['lane'],r['method']):r
               for r in detail}
    selected = {(r['panel'],r['target'],r['scenario']):r['plan'] for r in read('selection')}
    lookup = {(r['panel'],r['target'],r['scenario'],r['sample']):r for r in rows}
    if (len(metrics)!=len(detail) or len(lookup)!=len(rows)
            or set(lookup)!={(*k,s) for k in selected for s in study.TESTS}):
        raise ValueError('선택표와 검증표의 목록이 다릅니다.')
    for (panel,target,scenario),candidate in selected.items():
        runs = [lookup[panel,target,scenario,s] for s in study.TESTS]
        for r in runs:
            if (candidate!=r['plan'] or (r['seed'],r['trials'])!=study.TESTS[r['sample']]):
                raise ValueError('사전 선택과 검증 배정이 일치하지 않습니다.')
            for name in {candidate,'skip'}:
                tests = [metrics[r['sample'],panel,target,scenario,name,lane,m]
                         for lane in study.LANES for m in study.METHODS]
                if all(v['passed'] for v in tests)!=(True if name=='skip' else bool(r['passed'])):
                    raise ValueError('정확도 판정이 다릅니다.')
        ok = all(r['passed'] and r['saved_pct']>0 for r in runs)
        yield panel,target,scenario,candidate,ok,runs,metrics


def results(panels,target,scenario,lane,method,split=False):
    controls = {(r['panel'],r['target'],r['sample']):r for r in read('all48')}
    for panel,t,case,candidate,ok,runs,metrics in decisions():
        if panel not in panels or target!=t or case not in (scenario,'counts'):
            continue
        chosen = candidate if ok else 'skip'
        prefix = 'after' if ok else 'skip'
        money = panel in plan.CHIPS
        for chunk in ([[r] for r in runs] if split else [runs]):
            checks = [metrics[r['sample'],panel,t,case,chosen,lane,method] for r in chunk]
            def average(name):
                return fmean(r[name] for r in chunk) if chunk[0][name] is not None else None
            def accuracy(name):
                if name.endswith('rmse'):
                    return math.sqrt(fmean(v[name]**2 for v in checks))
                return fmean(v[name] for v in checks)
            key = 'cost_krw' if money else 'cycles'
            old,new = average('before_'+key),average(prefix+'_'+key)
            row = dict(panel=panel,target=t,scenario=case,lane=lane,method=method,
                       sample=chunk[0]['sample'] if split else 'pooled',
                       trials=sum(r['trials'] for r in chunk),selected=candidate,
                       accuracy_passed_both=all(r['passed'] for r in runs),
                       savings_confirmed=ok,plan=chosen,unit='KRW' if money else 'cycles',
                       saved_pct=100*(old-new)/old,saved_krw=old-new if money else None,
                       ideal_krw=average('ideal_krw'),skip_krw=average('skip_cost_krw'),
                       baseline_mean_stop=average('mean_stop'))
            for label,src in [('before','before'),('after',prefix)]:
                for field in ('boards','cycles','days','hours','hardware_krw','cost_krw'):
                    row[label+'_'+field] = average(src+'_'+field)
                n = row[label+'_boards']
                row[label+'_purchased'] = (None if not money else 0 if case=='owned'
                                          else max(n,48) if case=='prepaid48' else n)
                row[label+'_rmse'] = accuracy(label+'_rmse')
                row[label+'_exceed'] = accuracy(label+'_exceed')
            row['selected_passed'] = all(r['passed'] for r in chunk)
            row['selected_saved_pct'] = 100*(old-average('after_'+key))/old
            full = [controls[panel,t,r['sample']] for r in chunk] if money else []
            row['all48_rmse'] = math.sqrt(fmean(c['rmse']**2 for c in full)) if full else None
            row['all48_exceed'] = fmean(c['exceed'] for c in full) if full else None
            yield row


def schedule(row,seed):
    """Rows describe board positions, not the identities of preselected physical boards."""
    panel,choice = row['panel'],row['plan']
    rng = random.Random(seed)
    positions = (plan.XMC if panel=='XMC2016' else
                 tuple(range(1,10)) if panel=='STM32' else plan.TAL)
    perm = rng.sample(range(9),9)
    fixed = plan.PLANS.get(choice)
    if fixed:
        groups = list(plan.indices(fixed.k))
        slots = [groups[j] for j in plan.columns(fixed,perm,rng)]
    else:
        slots = [tuple(sorted(perm[i] for i in t)) for t in boot.BLOCK]*4
    for j,slot in enumerate(slots):
        rounds = [positions[i] for i in slot]
        checkpoint = 0 if fixed else max(24,12*(j//12+1))
        if panel=='STM32':
            collect = ('calendar' if fixed else 'day9_if_needed' if 9 in rounds and checkpoint>24
                       else 'calendar')
            through = None
        else:
            collect = 'fixed' if fixed else 'if_needed'
            through = positions[-1] if fixed or row['scenario']=='archive' else max(rounds)
        yield dict(panel=panel,plan=choice,seed=seed,board_position=j+1,block_end=checkpoint,
                   order=' '.join(str(i+1) for i in perm) if not fixed else '',
                   positions=' '.join(map(str,rounds)),run_through=through,collect=collect)


def show(rows):
    for r in rows:
        print(f"{r['panel']} · {r['sample']} · {r['scenario']} · 목표 {r['target']}%p · {r['plan']}")
        if r['selected']!=r['plan']:
            print(f"  {r['selected']}의 검증 조건이 충족되지 않아 기존 추정량을 유지합니다.")
        if r['unit']=='KRW':
            print(f"  총비용 {r['before_cost_krw']:,.0f} → {r['after_cost_krw']:,.0f}원"
                  f"   절감 {r['saved_krw']:,.0f}원 ({r['saved_pct']:.4f}%)")
            print(f"  사용 {r['before_boards']:.2f} → {r['after_boards']:.2f}대"
                  f"   구매 {r['before_purchased']:.2f} → {r['after_purchased']:.2f}대"
                  f"   가동 {r['before_hours']:.2f} → {r['after_hours']:.2f}시간")
        else:
            print(f"  단가 자료가 없어 판독 수만 비교합니다. {r['saved_pct']:.3f}% 감소")
        print(f"  판독 {r['before_cycles']:,.2f} → {r['after_cycles']:,.2f}회"
              f"   RMSE {r['before_rmse']:.6f} → {r['after_rmse']:.6f}%p"
              f"   목표 초과율 {r['before_exceed']:.3f} → {r['after_exceed']:.3f}%")
        if r['panel']=='STM32':
            print(f"  같은 달력에서 기존 적응형에 필요한 48대를 확보한 기준입니다."
                  f" 종료 대수만 결제하는 가상 비용은 {r['ideal_krw']:,.0f}원입니다.")
            print(f"  48대를 모두 추정에 쓰면 RMSE {r['all48_rmse']:.6f}%p,"
                  f" 초과율 {r['all48_exceed']:.3f}%입니다.")


def main():
    p = argparse.ArgumentParser(description='기존 RMSE와 목표 초과율을 함께 유지하는 측정 비용을 비교합니다.')
    p.add_argument('--chip',choices=('all',*PANELS),help='기본은 XMC2016, STM32, TalTech P6입니다.')
    p.add_argument('--target-rmse',type=float,choices=study.TARGETS,default=.4)
    p.add_argument('--scenario',choices=plan.SCENARIOS,default='base',
                   help='기본, 보유, 48대 선구매, 시간당 1만 원, XMC 101회 보존 순입니다.')
    p.add_argument('--lane',choices=study.LANES,default='fixed')
    p.add_argument('--method',choices=study.METHODS,default='residual')
    p.add_argument('--view',choices=('summary','split','schedule','screen'),default='summary')
    p.add_argument('--seed',type=int,help='배정표 예시를 생성할 시드입니다.')
    p.add_argument('--format',choices=('table','json','csv'),default='table')
    a = p.parse_args()
    panels = PANELS if a.chip=='all' else (a.chip,) if a.chip else (*plan.CHIPS,P6)
    try:
        study.verify()
        if a.view!='schedule' and a.seed is not None:
            p.error('--seed는 배정표를 만들 때만 사용해 주세요.')
        if a.view=='screen':
            rows = [r for r in read('screen') if r['panel'] in panels and r['target']==a.target_rmse]
            if not rows or a.scenario!='base':
                p.error('개발 심사표는 기본 시나리오의 XMC2016과 STM32에 있습니다.')
        else:
            rows = list(results(panels,a.target_rmse,a.scenario,a.lane,a.method,a.view=='split'))
            if a.view=='schedule':
                if len(rows)!=1:
                    p.error('배정표를 만들 기종 하나를 --chip으로 지정해 주세요.')
                rows = list(schedule(rows[0],boot.SEED if a.seed is None else a.seed))
    except (ValueError,OSError,KeyError) as exc:
        p.error(str(exc))
    if a.format=='json':
        print(json.dumps(rows,ensure_ascii=False,indent=2,allow_nan=False))
    elif a.format=='csv' or a.view in ('screen','schedule'):
        sys.stdout.write(taltech.csv_bytes(rows).decode('utf8'))
    else:
        show(rows)


if __name__=='__main__':
    main()
