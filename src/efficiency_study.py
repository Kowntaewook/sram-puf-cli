"""Select using a prior replay, then score the locked choices on paired random draws."""
from array import array
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math
import random
import sys

import boot
import compact_study
import correction
import efficiency_plan as plan
import guard_study
import margin
import margin_study
import relative
import residual
import residual_adjustment
import residual_study
import taltech

DEV = (20270218,20000)
TESTS = dict(fresh=(20270225,50000),confirm=(20270226,50000))
TARGETS = tuple(reversed(correction.TARGETS))
METHODS = ('residual','without_first_gain')
LANES = ('fixed','holdout')
TRAIN = {'STM32':'XMC+TalTech','XMC2016':'STM32+TalTech'}
OUT = plan.OUT
HASHES = {
    'src/efficiency_plan.py':'717b917b567e575826bfb970e739f3fd6c054d6d7b9e13c44a6ba4efd04b802a',
    'src/residual_study.py':'0a279c116c8a0d6ad4170af506660488498fd04934db3189b33cf37e8379b7cb',
    'results/residual/conditions.csv':'4f73ea8a0e39796c042f5dbc584a85a2d513b036b729d291b43da979f1b71cd8',
    'cost_inputs.json':'50df6f72ede6d15eef5008c1d12cf441d1a355120e22d71e5948b385d053a7e0',
    'data/xmc/boot_pairs.csv':'1c118082a9d0859bbf93e0df75ba6ab17c9fc6b259cd2f424aa969820a30d50e',
    'data/xmc/xmc2016.json':'682f9075b9069d683eb2f45f6e8c20089b187b7638e2c5ebcaabc086001eabef',
    'data/pair_counts.csv':'ea9fca72c96510a5ec62a2d13fd098052805ba7feabcf5fe2f9400f8050d7e35',
    'data/audit.json':'291b80eaa5caad0d4825de6adfb9b1fedb84de2e17cf553a04637a140cc9d217',
}


def verify():
    residual_study.verify()
    for path,sha in HASHES.items():
        taltech.check_hash(boot.ROOT/path,sha)


@lru_cache(None)
def previous():
    return {(r['panel'],r['lane'],r['target_rmse_pp']):r for r in residual.read('conditions')
            if r['sample']=='fresh' and r['subset']=='original'}


def paired(before,after,target):
    """Delta-method paired RMSE MCSE and paired Bernoulli MCSE in percentage points."""
    n = len(before)
    if not n==len(after)>1:
        raise ValueError('같은 배정의 오차 목록이 필요합니다.')
    a = math.sqrt(math.fsum(v*v for v in before)/n)
    b = math.sqrt(math.fsum(v*v for v in after)/n)
    old = sum(abs(e)>target for e in before)
    if before is after:
        made = saved = 0
        se = 0.
    else:
        made = saved = 0
        for v,w in zip(before,after):
            made += abs(v)<=target<abs(w)
            saved += abs(w)<=target<abs(v)
        # A zero empirical risk has no observed variability.
        ca,cb = (.5/a if a else 0.),(.5/b if b else 0.)
        se = math.sqrt(math.fsum((cb*w*w-ca*v*v-(b-a)/2)**2
                                 for v,w in zip(before,after))/(n*(n-1)))
    diff = (made-saved)/n
    rate_se = 100*math.sqrt(max(0.,(made+saved)/n-diff*diff)/(n-1))
    return dict(before_rmse=a,after_rmse=b,rmse_mcse=se,
                before_exceed=100*old/n,after_exceed=100*(old+made-saved)/n,
                exceed_mcse=rate_se,created=made,saved=saved,
                passed=int(b-a+2*se<=1e-12 and 100*diff+2*rate_se<=1e-12))


def estimates(path,slot,source,width):
    """A threshold change uses the existing algorithm in full, with a separate scoring target."""
    out = {}
    pred = None
    for t in TARGETS:
        if pred is None or pred[0].se>t:
            pred = compact_study.predict(path,9,t,slot,source)
            prefix = path[:pred[0].boards]
            choices = margin_study.candidates(prefix,9,slot,width,pred,t)
        x = pred[0]
        _,_,shape,old = margin_study.decisions(prefix,pred,choices,t)
        shift,action = residual_adjustment.decide(prefix,x,9,slot,pred[1],width,shape,old,t)
        out[t] = (x.boards,x.mean,shift,old[0] if action=='first_gain' else shift)
    return out


def baseline(panel,values,truth,seed,count):
    samples = {t:{(lane,m):array('d') for lane in LANES for m in METHODS} for t in TARGETS}
    usage = {t:[Counter() for _ in range(3)] for t in TARGETS}
    stops = {t:Counter() for t in TARGETS}
    train = margin.source_for(TRAIN.get(panel,'XMC+STM32'))
    width = residual_adjustment.previous.full.tail.history().width
    ticks = [[relative.ticks(v) for v in row] for row in values]
    cfg = plan.inputs('base')
    rng = random.Random(seed)
    for _ in range(count):
        boards,perm,cols = plan.draw(rng,len(values))
        path = [ticks[i][j] for i,j in zip(boards,cols*4)]
        slot = perm.index(0)
        left = estimates(path,slot,None,width)
        right = estimates(path,slot,train,train.width)
        used = {}
        for t in TARGETS:
            n = left[t][0]
            if n!=right[t][0]:
                raise ValueError('훈련 기준에 따라 종료 대수가 달라졌습니다.')
            stops[t][n] += 1
            if n not in used:
                used[n] = plan.usage(panel,cols,n,cfg)
            for hist,invoice in zip(usage[t],used[n]):
                hist[invoice] += 1
            for lane,(_,mu,full,less) in zip(LANES,(left[t],right[t])):
                samples[t][lane,'residual'].append((mu-truth)-full)
                samples[t][lane,'without_first_gain'].append((mu-truth)-less)
    if (seed,count)==DEV:
        for t in TARGETS:
            for (lane,method),v in samples[t].items():
                r = previous()[panel,lane,t]
                metrics = paired(v,v,t)
                if (r['seed']!=seed or r['trials']!=count
                        or any(stops[t][n]!=r['n'+str(n)] for n in boot.CHECKS)
                        or abs(metrics['before_rmse']-r[method+'_rmse_pp'])>1e-12
                        or abs(metrics['before_exceed']-r[method+'_exceed_pct'])>1e-12):
                    raise ValueError((panel,t,lane,method,'기존 결과와 다릅니다.'))
    return samples,usage,stops


def fixed_risks(chip,values,truth):
    pairs = plan.pair_panel(chip)
    tables = {k:plan.score_table(pairs,k) for k in range(2,10)}
    if len(values)!=len(pairs) or any(
            abs(a-b)>1e-12 for rv,rt in zip(values,tables[3]) for a,b in zip(rv,rt)):
        raise ValueError('기존 세 회차 점수가 재현되지 않습니다.')
    parts = {k:plan.variances(table) for k,table in tables.items()}
    if any(abs(math.fsum(map(math.fsum,table))/(len(table)*len(table[0]))-truth)>1e-12
           for table in tables.values()):
        raise ValueError('9회 평균 기준값이 달라졌습니다.')
    return tables,{name:plan.theoretical(p,len(pairs),parts[p.k]) for name,p in plan.PLANS.items()}


def fixed_errors(names,tables,truth,seed,count):
    """Use common board prefixes and independent substreams for extra boards and times."""
    result = {name:array('d') for name in names}
    if not names:
        return result
    groups = {}
    for name in sorted(names):
        p = plan.PLANS[name]
        groups.setdefault((p.k,p.design),[]).append(p)
    groups = {key:sorted(g) for key,g in groups.items()}
    total = len(tables[3])
    limit = max(p.n for g in groups.values() for p in g)
    rng = random.Random(seed)
    ext = random.Random(seed+100000)
    rngs = {k:random.Random(seed+200000+k) for k in tables}
    for _ in range(count):
        boards,perm,_ = plan.draw(rng,total)
        if limit>48:
            used = set(boards)
            boards.extend(ext.sample([b for b in range(total) if b not in used],min(72,total)-48))
        for (k,design),plans in groups.items():
            table = tables[k]
            largest = plans[-1]
            if design=='independent':
                # Always consume the same number regardless of other shortlisted plans.
                cols = plan.columns(plan.Plan(144//k,k,design),perm,rngs[k])
            else:
                cols = plan.columns(largest,perm,rngs[k])
            numerator = start = 0
            for p in plans:
                for j in range(start,p.n):
                    numerator += table[boards[j]][cols[j]]
                result[p.name].append(numerator/p.n-truth)
                start = p.n
    return result


def stop_plan(t):
    return f'stop_{t:.1f}'


def stats(panel,scenario,name,t,usage):
    if name in plan.PLANS:
        return plan.resource(panel,{plan.fixed_use(panel,plan.PLANS[name]):1},scenario)
    if name.startswith('stop_'):
        t = float(name[5:])
    index = 2 if name=='ideal' else int(name!='full' and not (
        scenario=='archive' and panel=='XMC2016'))
    return plan.resource(panel,usage[t][index],scenario)


def compare(samples,fixed,t,name):
    if name in fixed:
        other = {key:fixed[name] for key in samples[t]}
    elif name.startswith('stop_'):
        other = samples[float(name[5:])]
    elif name=='skip':
        other = samples[t]
    else:
        raise ValueError('지원하지 않는 비교 계획입니다.')
    return {key:paired(v,other[key],t) for key,v in samples[t].items()}


def evaluate(job):
    sample,seed,count,panel,values,truth,choices = job
    dev = sample=='dev'
    money = panel in plan.CHIPS
    samples,usage,stops = baseline(panel,values,truth,seed,count)
    scenarios = plan.SCENARIOS if money else ('counts',)
    limits = {t:min(math.sqrt(math.fsum(x*x for x in v)/count) for v in samples[t].values())
              for t in TARGETS}
    tables,risk = fixed_risks(panel,values,truth) if money else ({},{})
    def options(t):
        if not money:
            return ['skip']
        if not dev:
            return sorted({'skip',*(choices[panel,t,s] for s in scenarios)})
        return ['skip',*(stop_plan(u) for u in TARGETS if u!=t),
                *(name for name,rmse in risk.items() if rmse<=limits[t])]
    names = {name for t in TARGETS for name in options(t) if name in risk}
    fixed = fixed_errors(names,tables,truth,seed,count)
    selected,details,screen,profiles = [],[],[],[]
    for t in TARGETS:
        meta = dict(sample=sample,seed=seed,trials=count,panel=panel,target=t)
        tests = {name:compare(samples,fixed,t,name) for name in options(t)}
        accepted = [name for name,rows in tests.items() if all(r['passed'] for r in rows.values())]
        if dev and money:
            for name in [*risk,'skip',*(stop_plan(u) for u in TARGETS if u!=t)]:
                rows = tests.get(name,{})
                row = dict(panel=panel,target=t,plan=name,analytic_rmse=risk.get(name,''),
                           rmse_limit=limits[t],simulated=int(bool(rows)),passed=int(name in accepted),
                           base_krw=stats(panel,'base',name,t,usage)['cost_krw'])
                for metric in ('rmse','exceed'):
                    row['worst_'+metric+'_bound'] = max(
                        (r['after_'+metric]-r['before_'+metric]+2*r[metric+'_mcse']
                         for r in rows.values()),default='')
                screen.append(row)
        for n in boot.CHECKS:
            if stops[t][n]:
                profiles.append(dict(**meta,stop=n,hits=stops[t][n]))
        for scenario in scenarios:
            def price(name):
                return stats(panel,scenario,name,t,usage)
            if dev:
                pick = min(accepted,key=lambda k:(price(k)['cost_krw'],k!='skip',k)) if money else 'skip'
            else:
                pick = choices[panel,t,scenario]
            before,skip,ideal,after = map(price,('full','skip','ideal',pick))
            key = 'cost_krw' if money else 'cycles'
            saved = before[key]-after[key]
            def fields(prefix,rec):
                return {prefix+'_'+k:v for k,v in rec.items()}
            selected.append(dict(**meta,scenario=scenario,plan=pick,passed=int(pick in accepted),
                                 mean_stop=sum(k*v for k,v in stops[t].items())/count,
                                 **fields('before',before),**fields('skip',skip),**fields('after',after),
                                 ideal_krw=ideal['cost_krw'],saved_krw=saved if money else '',
                                 saved_pct=100*saved/before[key],unit='KRW' if money else 'cycles'))
            for name in dict.fromkeys(('skip',pick)):
                for (lane,method),r in tests[name].items():
                    details.append(dict(**meta,scenario=scenario,plan=name,lane=lane,method=method,**r))
    return selected,details,screen,profiles


def run(workers,development):
    verify()
    if development:
        samples = {'dev':DEV}
        choices = None
    else:
        samples = TESTS
        taltech.check_hash(OUT/'selection.csv','3c87713673a8d255594f44bad005ce0c4f4afc7be9d8527e07ff84de9f8ee598')
        locked = taltech.read_csv(OUT/'selection.csv')
        choices = {(r['panel'],float(r['target']),r['scenario']):r['plan'] for r in locked}
    panels = [(name,p,y) for name,p,y,ref in guard_study.panels(taltech.verify()) if ref==9]
    jobs = [(sample,seed,count,name,p,y,choices) for sample,(seed,count) in samples.items()
            for name,p,y in panels]
    tables = [[],[],[],[]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job,group in zip(jobs,pool.map(evaluate,jobs)):
            print(job[0],job[3],len(group[0]),flush=True)
            for out,rows in zip(tables,group):
                out.extend(rows)
    OUT.mkdir(parents=True,exist_ok=True)
    files = ('selection','development','screen','dev_stops') if development else (
        'validation','accuracy',None,'stops')
    for name,data in zip(files,tables):
        if name:
            (OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(data))


if __name__=='__main__':
    if len(sys.argv)<2 or sys.argv[1] not in ('develop','validate'):
        raise SystemExit('사용법  python3 src/efficiency_study.py develop|validate [작업 수]')
    run(int(sys.argv[2]) if len(sys.argv)>2 else 4,sys.argv[1]=='develop')
