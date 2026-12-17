"""Report the fixed interval extension on new assignments and independent audit samples."""
from concurrent.futures import ProcessPoolExecutor
import math
import sys
from statistics import fmean

import numpy as np

import boot
import interval_extension_method as method
import interval_method as ci
import interval_study as prior
import intervals
import rare_study as rare
import taltech

OUT = method.OUT
NEW = {'fresh':(20270411,100000),'confirm':(20270421,100000)}
DIAG = {'old_'+s:pair for s,pair in prior.TESTS.items()}
LOCK = {
    'src/interval_report.py':'d42433caaf60da6df77125b283077fa6f723f45e7c933ce31a84ef2c7378c908',
    'src/intervals.py':'db8d49f0fd1d69c930787885e33a47b06ba6c6f7318aebd3c35b244f00d1b06b',
    'results/intervals/coverage.csv':'bceacf1a3c06685a69a2fb49a1cb41a23fa0c0987b1901493ea4aa78b5b470ef',
    'results/intervals/stops.csv':'ee8e0554decfde834f7173bc9f51149a05356684e610a1fdceb85d148a99c209',
    'results/interval_extension/rare_fit.csv':'9bae7caee72e57e7e2145bb06a8ea948724ceceb180682c3797be9c7411dccbe',
    'src/interval_extension_method.py':'107c9998925db6bfc0d9a1a00263d42351726197cb22d2ca62bbde92434f601d',
    'src/rare_filter.cpp':'4104aa770ec2d0788dd4ee3b08dcc6369bec54c73307bb3fd6f7e62a16dcc24e',
    'src/rare_study.py':'60f1c12f1c5ca175e3470e661d70b3a6d6a25d6b558cb4dc58b3db893c550f0a',
    'validation/INTERVAL_EXTENSION_PLAN.md':'71372a6dbb690fa56ac6984be5041b63ebcbffc3e3a1f02898dfab53c76ca0c5',
}


def verify():
    rare.check()
    for name,digest in LOCK.items():
        taltech.check_hash(boot.ROOT/name,digest)


def write(name,rows):
    (OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def stats(triple,against,mask):
    # Triple contains point error and the two endpoint errors relative to the scoring truth.
    e,lo,hi = (v[mask] for v in triple)
    if np.any(lo>hi) or not np.isfinite([e,lo,hi]).all():
        raise ValueError('구간을 만들 수 없는 표본입니다.')
    n = len(e)
    hit = (lo<=0)&(hi>=0)
    ref = (against[1][mask]<=0)&(against[2][mask]>=0)
    delta = hit.astype(int)-ref
    hits = int(hit.sum())
    return dict(trials=n,hits=hits,**ci.coverage(hits,n),width_pp=float((hi-lo).mean()),
                estimate_low_pct=float((hi<0).mean()*100),estimate_high_pct=float((lo>0).mean()*100),
                bias_pp=float(e.mean()),rmse_pp=math.sqrt(float((e*e).mean())),
                gained=int((delta>0).sum()),lost=int((delta<0).sum()),delta_pp=float(100*delta.mean()),
                paired_mcse_pp=float(delta.std(ddof=1)*100/math.sqrt(n)) if n>1 else None,
                sparse=int(n<ci.MIN_CELL))


def local(panel,t,n,err):
    table = prior.table(panel)
    extra = method.rare_table()
    result = {}
    for stop in boot.CHECKS:
        mask = n==stop
        if not mask.any():
            continue
        for name,(a,b) in method.local_errors(panel,t,stop,table,extra).items():
            if name not in result:
                result[name] = err,err.copy(),err.copy()
            result[name][1][mask] -= b
            result[name][2][mask] -= a
    return result


def rare_validation(workers):
    parts = {s:rare.collect(s,workers) for s in NEW}
    groups = list(rare.STRATA)+[(.2,'early')]
    rows = []
    for s in (*NEW,'pooled'):
        chosen = list(NEW) if s=='pooled' else [s]
        for t,k in groups:
            ns = [24,36] if k=='early' else [k]
            chunks = [(n,parts[x][t,n]) for x in chosen for n in ns]
            stops = np.concatenate([np.full(len(a),n) for n,a in chunks])
            errors = np.concatenate([np.array(a) for _,a in chunks])
            variants = local('STM32',t,stops,errors)
            total = rare.STREAMS*sum(rare.RUNS[x][1] for x in chosen)//(4 if t==.5 else 1)
            for name,trip in variants.items():
                rows.append(dict(sample=s,panel='STM32',target=t,stop=k,method=name,against='by_stop',
                                 candidates=total,**stats(trip,variants['by_stop'],slice(None))))
    write('rare',rows)

def pair_values(panel):
    if panel in prior.design.CHIPS:
        return prior.design.pair_panel(panel)
    rows = taltech.read_csv(taltech.DATA/'pairs.csv')
    bits = math.prod(taltech.dimensions(panel))
    return [[100*int(r[f'c{i+2}_{j+2}'])/bits for i,j in boot.PAIRS]
            for r in rows if r['macro']==panel]


def audit_rows(panel,seed,count):
    """The interval calculation receives only the four moments of a separate random sample."""
    scores = np.asarray(pair_values(panel)).ravel()
    index = tuple(prior.policy.PANELS).index(panel)
    rng = np.random.Generator(np.random.PCG64([seed,9173,index]))
    out = {}
    for start in range(0,count,2000):
        size = min(2000,count-start)
        values = scores[rng.integers(len(scores),size=(size,method.PRIMARY))]
        for n in method.SIZES:
            sample = values[:,:n]
            mu = sample.mean(axis=1)
            v = sample-mu[:,None]
            squares = v*v
            sd = np.sqrt(squares.mean(axis=1))
            if np.any(np.ptp(sample,axis=1)==0):
                raise ValueError('독립 표본의 변동이 없습니다.')
            sk = (squares*v).mean(axis=1)/sd**3
            ku = (squares*squares).mean(axis=1)/sd**4-3
            for name in ('t','cf','adjusted'):
                lo,hi = method.pair_bounds(mu,sd,sk,ku,n,name)
                key = f'{name}_{n}'
                if key not in out:
                    out[key] = np.empty((3,count))
                out[key][:,start:start+size] = mu,lo,hi
    return out


def balanced(panel,values,truth,seed,count):
    data = {t:np.empty((4,count)) for t in prior.TARGETS}
    group = prior.policy.PANELS[panel]
    for j,(point,held,fixed,_) in enumerate(prior.draws(panel,values,seed,count)):
        for t,(n,mu,d,b) in point.items():
            data[t][:,j] = n,(mu-truth)-d,(mu-truth)-held[group][t][2],fixed[n][1]
    return data


def report(panel,t,s,seed,values,audit):
    n,own,held,se = values
    old = prior.table(panel)['transfer',t,0]['q']
    middle = method.medians(panel)[t]
    def normal(q):
        half = q*np.maximum(1e-12,se)
        return held,held-half,held+half
    variants = dict(transfer=normal(old),holdout_z=(held,held-1.96*se,held+1.96*se),
                    median=normal(middle))
    variants.update(local(panel,t,n,own))
    variants.update(audit)
    rows = []
    for k in ('all','early',*boot.CHECKS):
        mask = slice(None) if k=='all' else n<48 if k=='early' else n==k
        if k!='all' and not mask.any():
            continue
        for name,trip in variants.items():
            if name in audit and name!=f'adjusted_{method.PRIMARY}' and k!='all':
                continue
            ref = 'by_stop' if name in ('by_stop','directional','absolute') else 'transfer'
            rows.append(dict(sample=s,seed=seed,panel=panel,target=t,stop=k,method=name,
                             against=ref,**stats(trip,variants[ref],mask)))
    diag = dict(sample=s,panel=panel,target=t,train=ci.TRAIN[prior.policy.PANELS[panel]],
                max_multiplier=old,median_multiplier=middle,
                observed_q95=ci.rank95(np.abs(held)/np.maximum(se,1e-12)),
                se_pp=float(se.mean()),bias_pp=float(held.mean()),rmse_pp=math.sqrt(float((held**2).mean())))
    return rows,diag


def process(job):
    panel,values,truth,old = job
    pairs = pair_values(panel)
    if len(pairs)!=len(values) or abs(fmean(map(fmean,pairs))-truth)>1e-12:
        raise ValueError('독립 검증 표본의 9회 기준이 다릅니다.')
    results,diagnostics = [],[]
    config = DIAG if old else NEW
    arrays,observations = [],[]
    for s,(seed,count) in config.items():
        a = {} if old else audit_rows(panel,seed,count)
        for key in a:
            a[key] -= truth
        arrays.append(a)
        b = balanced(panel,values,truth,seed,count)
        observations.append(b)
        for t in prior.TARGETS:
            rows,d = report(panel,t,s,seed,b[t],a)
            results.extend(rows)
            diagnostics.append(d)
        print(s,panel,flush=True)
    a = {m:np.concatenate([part[m] for part in arrays],axis=1) for m in arrays[0]}
    for t in prior.TARGETS:
        b = np.concatenate([part[t] for part in observations],axis=1)
        rows,d = report(panel,t,'old_pooled' if old else 'pooled','',b,a)
        results.extend(rows)
        diagnostics.append(d)
    return results,diagnostics

def resources(panel,total,n):
    # Expected demand inside the independent design. Repeated requests can reuse a record.
    boards = total*(1-(1-1/total)**n)
    positions = 9*total*(1-(1-2/(9*total))**n)
    if panel=='STM32':
        reads = positions
    else:
        seq = prior.design.XMC if panel=='XMC2016' else prior.design.TAL
        def max_cdf(k):
            return (1-(1-math.comb(k,2)/36)/total)**n
        reads = total*math.fsum(seq[k-1]*(max_cdf(k)-max_cdf(k-1)) for k in range(2,10))
    return dict(panel=panel,total_boards=total,pairs=n,requested_positions=2*n,
                unique_boards=boards,unique_positions=positions,readouts=reads)


def replay(rows):
    previous = {}
    for name in ('coverage','stops'):
        for r in intervals.read(name):
            if r['method'] in ('by_stop','transfer','holdout_z'):
                previous['old_'+r['sample'],r['panel'],r['target'],r['stop'],r['method']] = r
    for r in rows:
        if not r['sample'].startswith('old_') or r['method'] not in ('by_stop','transfer','holdout_z'):
            continue
        key = tuple(r[k] for k in ('sample','panel','target','stop','method'))
        old = previous.pop(key)
        for k in ('trials','hits','width_pp','bias_pp','rmse_pp','estimate_low_pct','estimate_high_pct'):
            if abs(r[k]-old[k])>1e-9:
                raise ValueError((key,k,r[k],old[k]))
    if previous:
        raise ValueError('기존 결과가 누락되었습니다.')


def validate(workers):
    verify()
    jobs = prior.panels()
    rows,diagnostics = [],[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for part,diag in pool.map(process,[(*job,old) for old in (True,False) for job in jobs]):
            rows.extend(part)
            diagnostics.extend(diag)
    replay(rows)
    write('coverage',[r for r in rows if r['stop']=='all'])
    write('stops',[r for r in rows if r['stop']!='all'])
    write('diagnosis',diagnostics)
    write('cost',[resources(p,len(v),n) for p,v,_ in jobs for n in method.SIZES])


if __name__=='__main__':
    verify()
    workers = int(sys.argv[1]) if len(sys.argv)>1 else 7
    if '--rare' in sys.argv:
        rare_validation(workers)
    else:
        validate(workers)
