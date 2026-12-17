"""Paired evaluation of the frozen portable audit rules. NumPy for simulation only."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import sys
from tempfile import TemporaryDirectory

import numpy as np

import boot
import budget48_study as b
import conditional48_study as old
import portable48_fit as fit
import taltech

TESTS = dict(fresh=20271211,confirm=20271221)
COUNT = 300000
ATTEMPTS = 10000000
LOCK = {
    'src/portable48_fit.py':'da79f0681d52e31ecc7701e0648671ddc662358f2536076e6210f332fd55571a',
    'src/portable48_method.py':'ada1abf95f35cbd0d49fa6f1931ee70eb82f8ea68bd67a97ba1e3760011c6c3e',
    'validation/PORTABLE48_PLAN.md':'f38e7b2a5dce4e36f6a8b4aa22abc0a64d0c63d4c10e64adb2d930aa6e47a3bd',
    'results/portable48/selection.csv':'410acfc9232c09af1b58bed7280f48b9cb80d568a07f6d3e7bac28d79697017d',
    'results/portable48/screen.csv':'f93ae5efde05a434d15709d972eacb4ae56d0f683b2962a57a69f4ceb42a7e0a'
}


def verify():
    for path,digest in LOCK.items():
        taltech.check_hash(boot.ROOT/path,digest)
    if fit.choose(fit.read('screen'))!=fit.read('selection'):
        raise ValueError('Selection differs from the frozen screen.')


def compare(p,sample,boards,cols,ns,seed,extension=None):
    frame = fit.source.pairs(p).mean(axis=1)
    truth = frame.mean()
    x = fit.source.values(p)[boards,cols]
    bank,requests = {},{}
    for name,n,k in (('fixed46',46,7),('fixed40',40,8)):
        fn,requests[name] = b.fixed(p,boards,seed,n,k,truth)
        bank[name] = fn('cf')
    bank['pairs8'],requests['pairs8'] = b.reserve(p,boards,seed,8,truth)
    for row in fit.read('selection')+[dict(method='full24',n=24,bits=0),dict(method='reuse',n=24,bits=48)]:
        name,n,bits = row['method'],row['n'],row['bits']
        extra = np.zeros_like(boards)
        if name=='reuse':
            # Conditional on the assigned triple, the success probability is its pair average.
            y = b.rng(p,seed,800).binomial(bits,x[:,:n]/100)*100/bits
        else:
            extra[:,:n] = 511
            y = fit.audit(b.rng(p,seed,900+bits),frame,boards[:,:n],bits)
        trip,bad = fit.calc(y,bits,len(frame))
        trip[1:,bad] = trip[0,bad]
        bank[name] = trip-truth
        requests[name] = extra
    if extension:
        extension(p,frame,seed,boards,bank,requests)
    rows,prices = [],[]
    for t,stop in ns.items():
        if p=='STM32':
            bank['impute'] = old.calendar(x,boards,cols,stop,truth)['impute']
            requests['impute'] = np.zeros_like(boards)
        for k in ('all','early',24,36,48):
            mask = np.ones(len(stop),bool) if k=='all' else stop<48 if k=='early' else stop==k
            if not mask.any():
                continue
            ids = np.flatnonzero(mask)[:5000]
            base = b.baseline(p,cols[ids],stop[ids])
            for name,trip in bank.items():
                label = dict(sample=sample,panel=p,target=t,stop=k,method=name)
                score = score_interval(trip,bank['fixed46'],mask)
                rows.append(dict(**label,**score,exceed_pct=float(100*(abs(trip[0,mask])>t).mean())))
                price = b.charge(p,base,requests[name][ids])
                prices.append(dict(**label,**price))
    print(p,sample,len(boards),flush=True)
    return rows,prices


def score_interval(trip,ref,mask):
    invalid = trip[1]==trip[2]
    if not invalid.any():
        return dict(**b.previous.stats(trip,ref,mask),invalid=0)
    # Reject degenerate intervals even if their point equals the truth.
    check = trip.copy()
    check[1:,invalid] = 1.
    stats = b.previous.stats(check,ref,mask)
    stats['estimate_low_pct'] = float(100*((trip[2]<0)&~invalid)[mask].mean())
    stats['estimate_high_pct'] = float(100*((trip[1]>0)&~invalid)[mask].mean())
    return dict(**stats,invalid=int(invalid[mask].sum()))


def ordinary(job):
    p,sample = job
    seed = TESTS[sample]
    boards,cols = b.draw(p,seed,COUNT)
    return compare(p,sample,boards,cols,b.stopping(p,boards,cols),seed)


def replay(job):
    sample,records = job
    seed = TESTS[sample]+30
    boards,cols = fit.source.rare.complete(records,seed)
    return compare('STM32',sample,boards,cols,{.2:records[:,1]},seed)


def collect(parts,rare=False):
    for i,name in enumerate(('coverage','cost')):
        rows = [r for pair in parts for r in pair[i] if not rare or r['stop']!='all']
        pooled = old.aggregate(rows,bool(i))
        if not i:
            bad = defaultdict(int)
            for r in rows:
                bad[r['panel'],r['target'],r['stop'],r['method']] += r['invalid']
            for r in pooled:
                r['invalid'] = bad[r['panel'],r['target'],r['stop'],r['method']]
        fit.write(('rare_' if rare else '')+name,rows+pooled)


def run(workers,rare):
    verify()
    if rare:
        jobs = []
        with TemporaryDirectory() as tmp:
            exe = fit.source.rare.build(tmp)
            for sample,seed in TESTS.items():
                records = np.concatenate(fit.source.paths(exe,seed*100,ATTEMPTS,workers))
                jobs.append((sample,records))
        with ProcessPoolExecutor(max_workers=min(2,workers)) as pool:
            collect(list(pool.map(replay,jobs)),True)
    else:
        jobs = [(p,s) for p in b.PANELS for s in TESTS]
        with ProcessPoolExecutor(max_workers=workers) as pool:
            collect(list(pool.map(ordinary,jobs)))


if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 3,'--rare' in sys.argv)
