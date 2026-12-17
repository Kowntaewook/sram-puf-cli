"""Paired evaluation of the locked conditional model and an uncalibrated calendar check."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from tempfile import TemporaryDirectory
import sys

import numpy as np

import boot
import budget48_report as report
import budget48_study as b
import conditional48_fit as fit
import conditional48_method as rule
import joint_study
import taltech

TESTS = dict(fresh=20270911,confirm=20270921)
REPEATS = 300000
SPARSE = 20000000
LOCK = {
    "results/conditional48/calibration.csv": "54f1c42846c63bce6f70faf4681950f94c90d707f799f836eed80cc8d6cf7b69",
    "results/conditional48/causes.csv": "8d18d52163629343b33680fd7a4c55ff6eb07e4e6837c081bcaf56ef97690680",
    "results/conditional48/choices.csv": "934c7fe0d2be39d529ad06ec904430bc90df2d099993f1575e5f39a3dc31ff5a",
    "results/conditional48/tail.csv": "e38b40575ce9a3bd08c74114a8fc9ca376c46fa3626dd177f6d245ad775b77e7",
    "src/conditional48_diagnosis.py": "e276cd9f95e9a453ef9b24f554d3fd62a6368eb3d2f89766abcb0187e916937d",
    "src/conditional48_fit.py": "ea0bdd9280c12f2cda4adc2dc1c80e4566a95557d8aa89406a4ca69bc33af0bd",
    "src/conditional48_method.py": "9759de179dd5e0c5fa7d49878d6a248b26ae8d945181f2d13990ff3588f39a0a",
    "validation/CONDITIONAL48_PLAN.md": "0c1617a8b64d5992da4e10a0aafec0817cb5c2139d251ece2ab5c9e6f2f6bc39",
    "src/budget48_rare.py": "c656a679453fe5057fb1a2d1475674ce38462cb4b0a630fab1c2a0636ed8959b",
    "src/budget48_report.py": "799618862b7c48e71eaa75a820b3cb11e718d418a7884bf32727dd81af021497",
    "src/budget48_check.py": "3970a5fb003fdf7f899a05722f10994517791f1e370ccbaf45df19200cdf5ecc",
    "data/xmc/xmc2015.json": "74899b6439eda3b73e3bdda586918508f698fe9f31195a7173319a52e75a4002"
}


def verify():
    report.verify()
    for path,digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path,digest)


@lru_cache(None)
def raw():
    return {(r['panel'],r['target'],r['stop']):r for r in rule.read('choices') if not r['trim']}


def stopped_points(p,boards,cols,ns,truth):
    """Check the previous integer decisions on every path."""
    grid = [[b.relative.ticks(float(x)) for x in row] for row in fit.values(p)]
    width = b.prior.old.residual_adjustment.previous.full.tail.history().width
    out = {t:np.empty(len(boards)) for t in ns}
    for start in range(0,len(boards),5000):
        for j,(ids,c) in enumerate(zip(boards[start:start+5000].tolist(),
                                        cols[start:start+5000].tolist()),start):
            path = [grid[i][k] for i,k in zip(ids,c)]
            est = b.prior.old.estimates(path,joint_study.design_slot(c),None,width)
            for t in out:
                n,mu,d,_ = est[t]
                if n!=ns[t][j]:
                    raise ValueError('기존 추정과 종료 대수가 다릅니다.')
                out[t][j] = (mu-truth)-d
    return out


def signed(x,truth,row):
    a = fit.anchors(x,[row['trim']])[0]-truth
    return np.array([a-row['right_error'],a-row['left_error']])


def ranked(x,n,p,t,truth,local,table):
    edges = np.array(local[1:],copy=True)
    for k in (24,36):
        mask = n==k
        if mask.any():
            edges[:,mask] = signed(x[mask,:k],truth,table[p,t,k])
    return np.vstack((local[0],edges))


def paired_scores(p,seed,boards):
    v = fit.pairs(p)
    rng = b.rng(p,seed,210)
    labels = rng.integers(len(v),size=(len(boards),12))
    tail = rng.permuted(np.broadcast_to(np.arange(36,48),labels.shape),axis=1)
    take = b.slots(labels,tail)[:,:8]
    cols = rng.integers(36,size=labels.shape)[:,:8]
    return v[boards[np.arange(len(boards))[:,None],take],cols]


def calendar(x,boards,cols,n,truth):
    """Reuse only paid days in the two partial arms. Complete is a paid control."""
    pair_idx = np.array([boot.PAIRS.index(tuple(i for i in g if i!=8)) if 8 in g else 0
                         for g in boot.TRIPLES])
    pairs = fit.pairs('STM32')[boards,pair_idx[cols]]
    last = b.TRIPLE_MASK[cols]>=256
    out = {m:np.empty((3,len(n))) for m in ('partial','impute','complete')}
    for stop in boot.CHECKS:
        mask = n==stop
        if not mask.any():
            continue
        f = min(36,stop)
        front = x[mask,:f]
        complete = x[mask,f:]
        used = last[mask,:f]
        missing = last[mask,f:] & (stop<48)
        if np.any(used.sum(1)!=f//3):
            raise ValueError('균형 날짜 배정이 다릅니다.')
        delta = np.where(used,front-pairs[mask,:f],0).sum(1)/(f//3)
        partial = np.where(missing,pairs[mask,f:],complete)
        imputed = partial+missing*delta[:,None]
        for name,z in [('impute',imputed),('partial',partial),('complete',complete)]:
            obs = rule.split_interval(stop,front.mean(1),z.mean(1),z.std(axis=1,ddof=1))
            out[name][:,mask] = np.array(obs)-truth
    return out


def compare(p,t,n,x,boards,cols,truth,point,controls):
    local = np.array(b.previous.local(p,t,n,point)['directional'])
    out = dict(controls,directional=local,
               conditional=ranked(x,n,p,t,truth,local,rule.calibration()),
               raw_rank=ranked(x,n,p,t,truth,local,raw()))
    if p=='XMC2016':
        # Only the early paths are scored with historical calibration.
        out['history'] = ranked(x,n,'XMC2015',t,truth,local,rule.calibration())
    else:
        out.update(calendar(x,boards,cols,n,truth))
    return out


def describe(sample,p,t,ns,bank,cols,requests):
    rows,prices = [],[]
    ref = bank['sensitivity']
    for k in ('all','early',24,36,48):
        mask = np.ones(len(ns),bool) if k=='all' else ns<48 if k=='early' else ns==k
        if not mask.any():
            continue
        ids = np.flatnonzero(mask)[:5000]
        base = b.baseline(p,cols[ids],ns[ids])
        charges = {}
        for name,trip in bank.items():
            if name=='history' and k in ('all',48):
                continue
            if not np.isfinite(trip).all() or np.any(trip[1]>trip[2]):
                raise ValueError('구간 오류')
            desc = dict(sample=sample,panel=p,target=t,stop=k,method=name)
            score = b.previous.stats(trip,ref,mask)
            rows.append(dict(**desc,**score,exceed_pct=100*float(np.mean(abs(trip[0,mask])>t))))
            key = 'sensitivity' if name=='sensitivity' or (p,t) not in rule.FOCUS else (
                'pairs' if name.startswith('pair') else 'complete' if name=='complete' else 'none')
            if key not in charges:
                if key=='none':
                    extra = np.zeros_like(base)
                elif key=='complete':
                    extra = b.TRIPLE_MASK[cols[ids]]
                else:
                    extra = requests[key][ids]
                charges[key] = b.charge(p,base,extra)
            prices.append(dict(**desc,**charges[key]))
    return rows,prices


def evaluate(p,sample,boards,cols,ns,seed):
    truth = fit.pairs(p).mean()
    fn,extra = b.fixed(p,boards,seed,46,7,truth)
    ref = fn('cf')
    requests = {'sensitivity':extra}
    controls = {'sensitivity':ref}
    if p in ('STM32','XMC2016'):
        x = fit.values(p)[boards,cols]
        point = stopped_points(p,boards,cols,ns,truth)
        controls['pair_t'],requests['pairs'] = b.reserve(p,boards,seed,8,truth)
        if p=='XMC2016':
            y = paired_scores(p,seed,boards)
            err = controls['pair_t'][0]
            if not np.allclose(y.mean(1)-truth,err,atol=1e-12,rtol=0):
                raise ValueError('짝지은 쌍 점수가 일치하지 않습니다.')
            for name,source,table in [('pair_rank',p,rule.calibration()),('pair_raw',p,raw()),
                                       ('pair_history','XMC2015',rule.calibration())]:
                control = signed(y,truth,table[source,'pairs',8])
                controls[name] = np.vstack((err,control))
    rows,prices = [],[]
    for t,stop in ns.items():
        if (p,t) in rule.FOCUS:
            bank = compare(p,t,stop,x,boards,cols,truth,point[t],controls)
        else:
            bank = dict(sensitivity=ref,conditional=ref)
        part,cost = describe(sample,p,t,stop,bank,cols,requests)
        rows.extend(part)
        prices.extend(cost)
    print(p,sample,len(boards),flush=True)
    return rows,prices


def normal(job):
    p,sample = job
    seed = TESTS[sample]
    boards,cols = b.draw(p,seed,REPEATS)
    return evaluate(p,sample,boards,cols,b.stopping(p,boards,cols),seed)


def sparse(job):
    sample,records = job
    seed = TESTS[sample]+30
    boards,cols = fit.rare.complete(records,seed)
    return evaluate('STM32',sample,boards,cols,{.2:records[:,1]},seed)

def aggregate(rows,cost=False):
    from collections import defaultdict
    import math
    groups = defaultdict(list)
    for row in rows:
        groups[row['panel'],row['target'],row['stop'],row['method']].append(row)
    pooled = []
    for group in groups.values():
        if len({r['sample'] for r in group})!=len(group):
            raise ValueError('배정 표본 중복')
        key = 'cost_trials' if cost else 'trials'
        n = sum(r[key] for r in group)
        row = dict(group[0],sample='pooled')
        row[key] = n
        def avg(field):
            return math.fsum(r[key]*r[field] for r in group)/n
        if cost:
            row['peak'] = max(r['peak'] for r in group)
            for field in ('before_boards','boards','before_cycles','cycles','before_cost','cost','added'):
                row[field] = avg(field)
            row['added_mcse'] = (math.hypot(*(r[key]*r['added_mcse'] for r in group))/n
                                 if all(r['added_mcse'] is not None for r in group) else None)
        else:
            for field in ('hits','gained','lost'):
                row[field] = sum(r[field] for r in group)
            row.update(b.ci.coverage(row['hits'],n),sparse=int(n<b.ci.MIN_CELL))
            for field in ('estimate_low_pct','estimate_high_pct','bias_pp','width_pp','exceed_pct'):
                row[field] = avg(field)
            row['rmse_pp'] = math.sqrt(math.fsum(r[key]*r['rmse_pp']**2 for r in group)/n)
            change = (row['gained']-row['lost'])/n
            row['delta_pp'] = 100*change
            discord = (row['gained']+row['lost'])/n
            row['paired_mcse_pp'] = 100*math.sqrt(max(0.,discord-change**2)/(n-1)) if n>1 else None
        pooled.append(row)
    return pooled


def validate(workers,rare):
    verify()
    if rare:
        jobs = []
        with TemporaryDirectory() as tmp:
            exe = fit.rare.build(tmp)
            for sample,seed in TESTS.items():
                streams = fit.paths(exe,seed*100,SPARSE,workers)
                jobs.append((sample,np.concatenate(streams)))
                print(sample,'sparse',len(jobs[-1][1]),flush=True)
        with ProcessPoolExecutor(max_workers=min(workers,2)) as pool:
            parts = list(pool.map(sparse,jobs))
    else:
        jobs = [(p,s) for p in b.PANELS for s in TESTS]
        with ProcessPoolExecutor(max_workers=workers) as pool:
            parts = list(pool.map(normal,jobs))
    for i,view in enumerate(('coverage','cost')):
        rows = [r for pair in parts for r in pair[i]]
        if rare:
            rows = [r for r in rows if r['stop']!='all']
        fit.write(('rare_' if rare else '')+view,rows+aggregate(rows,bool(i)))


if __name__=='__main__':
    validate(int(sys.argv[1]) if len(sys.argv)>1 else 4,'--rare' in sys.argv)
