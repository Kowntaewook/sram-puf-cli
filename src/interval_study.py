"""Reproduce the prior point estimates, then freeze interval widths on separate draws."""
from array import array
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math
import random
import sys

import boot
import compact_policy as policy
import efficiency
import efficiency_plan as design
import efficiency_study as old
import guard_study
import interval_method as ci
import margin
import relative
import taltech

OUT = taltech.OUT/'intervals'
TARGETS = old.TARGETS
CALIBRATE = (20270301,100000)
TESTS = dict(fresh=(20270311,50000),confirm=(20270321,50000))
REPLAY = old.TESTS['fresh']
HASHES = {
    'src/interval_method.py':'a672fbbb6bba9bfdc09dd24bbcbe56b210b60b38dd4a14c0842e56e8ba43b19a',
    'src/efficiency_study.py':'9d33f55cf49cd0c9736e55f1d2851f1cdafdb420d17f610e26b160eb36438624',
    'results/efficiency/selection.csv':'3c87713673a8d255594f44bad005ce0c4f4afc7be9d8527e07ff84de9f8ee598',
    'results/efficiency/accuracy.csv':'b1a18318fb991e4cd344a364bb28cc032ee08f361c4844b0a18fdf2cf417ba74',
    'results/efficiency/stops.csv':'37f8c0ab94259bb6b20214888b97aafd96134e15e0c0c7909b934ad204b081ca',
    'results/efficiency/all48.csv':'e1f7690546cfc42145cbcd95a63e3f671424b5d115f3a7aee7222a68d31b42ff',
    'results/efficiency/validation.csv':'29590e8ee8f49423361b0019ec88555b04b178e634d923cadbdf7d3c94aa4c3c',
}


def verify():
    old.verify()
    for path,sha in HASHES.items():
        taltech.check_hash(boot.ROOT/path,sha)


def panels():
    verify()
    return [(p,values,truth) for p,values,truth,ref in guard_study.panels(taltech.verify()) if ref==9]


@lru_cache(None)
def plans():
    selected = {(p,t):name if ok else 'skip' for p,t,s,name,ok,_,_ in efficiency.decisions()
                if s in ('base','counts')}
    if set(selected)!={(p,t) for p in policy.PANELS for t in TARGETS}:
        raise ValueError('기존 채택안 목록이 다릅니다.')
    return selected


def fixed_stats(path):
    """Unconditional controls on the same permutations. Never used for the stopping call."""
    total = squares = 0
    out = {}
    for n,v in enumerate(path,1):
        total += v
        squares += v*v
        if n in boot.CHECKS:
            se = math.sqrt((n*squares-total*total)/(n*n*(n-1)*relative.SCALE**2))
            out[n] = total/(n*relative.SCALE),se
    return out


def independent(panel,seed):
    scheduled = {t:design.PLANS[plans()[panel,t]] for t in TARGETS if plans()[panel,t]!='skip'}
    if not scheduled:
        return lambda boards: {}
    if any(p.design!='independent' or p.n>48 for p in scheduled.values()):
        raise ValueError('기존 고정 설계와 다른 형식입니다.')
    pairs = design.pair_panel(panel)
    tables = {k:design.score_table(pairs,k) for k in sorted({p.k for p in scheduled.values()})}
    # Reproduce the original streams for the audit. Use distinct streams by k for new draws.
    rngs = {k:random.Random(seed+200000+k if seed==REPLAY[0] else f'interval/{seed}/{k}')
            for k in tables}

    def sample(boards):
        cols = {k:design.columns(design.Plan(design.LIMIT//k,k,'independent'),(),rngs[k]) for k in tables}
        out = {}
        for t,p in scheduled.items():
            values = [tables[p.k][boards[j]][cols[p.k][j]] for j in range(p.n)]
            mean = sum(values)/p.n
            se = math.sqrt(math.fsum((v-mean)**2 for v in values)/(p.n*(p.n-1)))
            out[t] = p.n,mean,se
        return out
    return sample


def draws(panel,values,seed,count,training=False):
    """Draws do not receive the scoring mean. Each estimator reads its stopped prefix."""
    ticks = [[relative.ticks(v) for v in row] for row in values]
    rng = random.Random(seed)
    group = policy.PANELS[panel]
    folds = [g for g in policy.GROUPS if (g!=group)==training]
    sources = {g:margin.source_for(ci.TRAIN[g]) for g in folds}
    width = old.residual_adjustment.previous.full.tail.history().width
    extra = independent(panel,seed)
    for _ in range(count):
        boards,perm,cols = design.draw(rng,len(values))
        path = [ticks[i][j] for i,j in zip(boards,cols*4)]
        slot = perm.index(0)
        main = old.estimates(path,slot,None,width)
        held = {g:old.estimates(path,slot,src,src.width) for g,src in sources.items()}
        if any(rows[t][0]!=main[t][0] for rows in held.values() for t in TARGETS):
            raise ValueError('훈련 기준에 따라 종료 시점이 달라졌습니다.')
        yield main,held,fixed_stats(path),extra(boards)


def fit(job):
    panel,values,truth = job
    errors = defaultdict(lambda:array('d'))
    for point,held,fixed,extra in draws(panel,values,*CALIBRATE,training=True):
        for t,(n,mu,d,b) in point.items():
            for name,shift in (('residual',d),('reduced',b)):
                value = abs((mu-truth)-shift)
                errors[name,t,n].append(value)
                errors[name,t,0].append(value)
            for group,rows in held.items():
                z = abs((mu-truth)-rows[t][2])/max(fixed[n][1],1e-12)
                errors[group,t,0].append(z)
            if t in extra:
                errors['plan',t,0].append(abs(extra[t][1]-truth))
    for name in ('residual','reduced'):
        for t in TARGETS:
            for n in boot.CHECKS:
                errors[name,t,n]
    return [dict(panel=panel,point=name,target=t,stop=n,trials=len(a),
                 q=ci.rank95(a) if len(a)>=ci.MIN_CELL else None)
            for (name,t,n),a in sorted(errors.items())]


def combine(rows):
    """Worst training-panel quantile. The entire test family is omitted at both steps."""
    out = [r for r in rows if r['point'] not in policy.GROUPS]
    for panel,g in policy.PANELS.items():
        for t in TARGETS:
            parts = [r for r in rows if r['point']==g and r['target']==t]
            if {r['panel'] for r in parts}!={p for p,h in policy.PANELS.items() if h!=g}:
                raise ValueError('제외한 집단이 보정 자료에 섞였거나 훈련 패널이 빠졌습니다.')
            out.append(dict(panel=panel,point='transfer',target=t,stop=0,
                            trials=CALIBRATE[1],q=max(r['q'] for r in parts)))
    return out


def table(panel):
    return {(r['point'],float(r['target']),int(r['stop'])):
            dict(q=float(r['q']) if r['q'] else None,trials=int(r['trials']))
            for r in taltech.read_csv(OUT/'calibration.csv') if r['panel']==panel}


def audit(job):
    panel,values,truth = job
    group = policy.PANELS[panel]
    totals = defaultdict(lambda:[0.,0])
    stops = Counter()

    def add(name,t,e):
        cell = totals[name,t]
        cell[0] += e*e
        cell[1] += abs(e)>t

    for point,held,fixed,extra in draws(panel,values,*REPLAY):
        for t,(n,mu,d,b) in point.items():
            stops[t,n] += 1
            raw = mu-truth
            add('residual',t,raw-d)
            add('reduced',t,raw-b)
            add('holdout',t,raw-held[group][t][2])
            add('selected',t,extra[t][1]-truth if t in extra else raw-d)
            if panel in design.CHIPS:
                add('all48',t,fixed[48][0]-truth)
    previous = {(r['target'],r['lane'],r['method']):r for r in efficiency.read('accuracy')
                if r['sample']=='fresh' and r['panel']==panel and r['scenario'] in ('base','counts')
                and r['plan']==plans()[panel,r['target']]}
    control = {r['target']:r for r in efficiency.read('all48') if r['sample']=='fresh' and r['panel']==panel}
    reference = {(r['target'],r['stop']):r['hits'] for r in efficiency.read('stops')
                 if r['sample']=='fresh' and r['panel']==panel}
    if dict(stops)!=reference:
        raise ValueError((panel,'이전 종료 빈도와 다릅니다.'))
    out = []
    for (name,t),(ss,hits) in totals.items():
        if name=='all48':
            oldrow,prefix = control[t],''
        else:
            lane = 'holdout' if name=='holdout' else 'fixed'
            method = 'without_first_gain' if name=='reduced' else 'residual'
            oldrow = previous[t,lane,method]
            prefix = 'after_' if name=='selected' else 'before_'
        rmse,rate = math.sqrt(ss/REPLAY[1]),100*hits/REPLAY[1]
        if abs(rmse-oldrow[prefix+'rmse'])>1e-11 or abs(rate-oldrow[prefix+'exceed'])>1e-12:
            raise ValueError((panel,t,name,rmse,rate,oldrow))
        out.append(dict(panel=panel,target=t,method=name,rmse=rmse,exceed=rate,
                        n24=stops[t,24],n36=stops[t,36],n48=stops[t,48]))
    return out


def calibrate(workers):
    jobs = panels()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        fits = [pool.submit(fit,job) for job in jobs]
        audits = [pool.submit(audit,job) for job in jobs]
        rows = []
        for job,task in zip(jobs,fits):
            rows.extend(task.result())
            print('calibration',job[0],flush=True)
        check = [r for task in audits for r in task.result()]
    OUT.mkdir(parents=True,exist_ok=True)
    for name,data in [('calibration',combine(rows)),('sources',[r for r in rows if r['point'] in policy.GROUPS]),
                      ('replay',check)]:
        (OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(data))


if __name__=='__main__':
    calibrate(int(sys.argv[1]) if len(sys.argv)>1 else 4)
