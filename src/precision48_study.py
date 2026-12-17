"""Paired XMC audit replay. Use NumPy for simulation and existing finite-frame inputs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from math import sqrt

import numpy as np

import boot
import budget48_study as b
import conditional48_study as old
import portable48_confirm as previous
import portable48_fit as fit
import portable48_lean as lean
import portable48_study as study
import precision48_method as rule
import precision48_design as design
import taltech

SEEDS = dict(fresh=20280511,confirm=20280521)
FOLLOW = dict(fresh=20280611,confirm=20280621)
COUNT = 500000
LOCK = {
    'src/precision48_design.py':'720f08ab7d864f9875870a54a50856c12c8269db8f0df9a3372bee6fdb146675',
    'validation/PRECISION48_FOLLOWUP.md':'fa9dcaa787a597f121af2fbaee51a0940ecba2890e9965d52777a5de8e382adb',
    'src/precision48_method.py':'a280a7d4e435a3b40d1ff0de6b3a0232b93f591e3a1e9634f64cecdbb3b65b33',
    'validation/PRECISION48_PLAN.md':'5e70cb65bdccc05fe4314c8041098ec19c318e4868092e1b63b14bb909e0c794'
}


def verify():
    previous.verify()
    for path,digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path,digest)


def write(name,rows):
    rule.OUT.mkdir(exist_ok=True,parents=True)
    (rule.OUT/(name+'.csv')).write_bytes(taltech.csv_bytes(rows))


def components(frame,n,within):
    between = (1/n-1/len(frame))*frame.var(ddof=1)
    noise = within/n
    return dict(between=between,within=noise,within_pct=100*noise/(between+noise),
                raw_rmse_pp=sqrt(between+noise))


def variance_rows():
    p = 'XMC2016'
    frame = fit.source.pairs(p).mean(1)
    k7 = b.table(p,7)[0].var(1).mean()
    yield dict(method='fixed46',n=46,bits=None,**components(frame,46,k7))
    for n,m in ((24,48),(30,32),(36,32)):
        for name,bits in [('lean',m),('raw512',rule.BITS),('full',0)]:
            within = (frame*(100-frame)).mean()/bits if bits else 0.
            yield dict(method=name,n=n,bits=bits,**components(frame,n,within))


def stabilized(full,observed,total,bits):
    n = full.shape[1]
    noise = (full*(100-full)).mean(1)/(n*bits) if bits else 0.
    center,half = rule.stabilized(n,total,observed.mean(1),np.median(full,axis=1),
                                  full.std(1,ddof=1),noise)
    return np.stack([center,center-half,center+half])


def candidates(p,seed,frame,boards,n,m,follow=False):
    ids = boards[:,:n]
    truth = frame.mean()
    full = frame[ids]
    old_rng = b.rng(p,seed,1900+m) if p=='XMC2016' else np.random.default_rng([seed,15,m])
    raw = fit.audit(old_rng,frame,ids,m)
    bank = {'lean':fit.calc(raw,m,len(frame))[0]-truth}
    if np.any(bank['lean'][1]==bank['lean'][2]):
        raise ValueError('Degenerate reference interval.')
    if follow:
        rng = np.random.default_rng([seed,len(frame),n,806])
        first = rng.binomial(design.BITS,full/100)
        rest = rng.binomial(rule.BITS-design.BITS,full/100)
        for bits,counts in ((design.BITS,first),(rule.BITS,first+rest)):
            bank[f'stable{bits}'] = stabilized(full,counts*100/bits,len(frame),bits)-truth
        return bank
    for bits in ([rule.BITS,128,0] if p=='XMC2016' else [rule.BITS]):
        rng = np.random.default_rng([seed,len(frame),n,bits,805])
        draws = fit.audit(rng,frame,ids,bits) if bits else full
        name = f'stable{bits}' if bits else 'limit'
        bank[name] = stabilized(full,draws,len(frame),bits)-truth
        if p=='XMC2016' and bits!=128:
            bank['cf512' if bits else 'fullCF'] = fit.calc(draws,bits,len(frame))[0]-truth
    return bank


def strata(ns):
    for stop,mask in [('all',np.ones(len(ns),bool)),('early',ns<48),
                      *((k,ns==k) for k in (24,36,48))]:
        if mask.any():
            yield stop,mask


def compare(job):
    p,sample,follow = job
    seed = (FOLLOW if follow else SEEDS)[sample]
    frame = fit.source.pairs(p).mean(1)
    if p=='XMC2016':
        boards,cols = b.draw(p,seed,COUNT)
        stops = b.stopping(p,boards,cols)
        fn,requests = b.fixed(p,boards,seed,46,7,frame.mean())
        fixed = fn('cf')
    else:
        boards,cols,stops = fit.draw15(seed,COUNT)
    scores,prices = [],[]
    for n in sorted(set(rule.PREFIX.values())):
        targets = [t for t,size in rule.PREFIX.items() if size==n]
        m = 48 if n==24 else 32
        for t in targets:
            choice = lean.select(len(frame),t)
            original = (24,48) if choice=='economy' else lean.budget.rules.BITS[choice]
            if (n,m)!=original:
                raise ValueError('The prefix differs from the original lean audit.')
        bank = candidates(p,seed,frame,boards,n,m,follow)
        if p=='XMC2016':
            bank['fixed46'] = fixed
        for t in targets:
            if follow:
                bank['staged'] = np.where(stops[t]==24,bank['stable512'],bank['stable40'])
            for stop,mask in strata(stops[t]):
                if p=='XMC2016':
                    ids = np.flatnonzero(mask)[:5000]
                    base = b.baseline(p,cols[ids],stops[t][ids])
                    extra = np.zeros_like(base)
                    extra[:,:n] = 511
                    # Same masks for lean and every prefix variant on every path.
                    shared = b.charge(p,base,extra)
                    ref = b.charge(p,base,requests[ids])
                for method,trip in bank.items():
                    label = dict(sample=sample,panel=p,target=t,stop=stop,method=method)
                    scores.append(dict(**label,**study.score_interval(trip,bank['lean'],mask),
                                       exceed_pct=100*(abs(trip[0,mask])>t).mean()))
                    if p=='XMC2016':
                        prices.append(dict(**label,**(ref if method=='fixed46' else shared)))
    return scores,prices


def run(workers,follow=False):
    verify()
    jobs = [(p,s,follow) for p in ('XMC2016','XMC2015') for s in SEEDS]
    scores,prices = [],[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job,(rows,costs) in zip(jobs,pool.map(compare,jobs)):
            scores.extend(rows)
            prices.extend(costs)
            print(*job,'done',flush=True)
    pooled = old.aggregate(scores)
    for row in pooled:
        row['invalid'] = sum(r['invalid'] for r in scores
                             if all(r[k]==row[k] for k in ('panel','target','stop','method')))
    if not follow:
        write('variance',list(variance_rows()))
    write('follow_xmc' if follow else 'xmc',scores+pooled)
    write('follow_cost' if follow else 'cost',prices+old.aggregate(prices,True))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('workers',type=int,nargs='?',default=2)
    parser.add_argument('--follow',action='store_true')
    args = parser.parse_args()
    run(args.workers,args.follow)
