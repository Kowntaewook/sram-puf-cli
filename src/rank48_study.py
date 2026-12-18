"""Paired switch and rank replays with a separate early boot window."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import fsum, sqrt
from statistics import NormalDist
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import rank48_method as rule
import switch48_study as base
from switch48_study import PANELS, PREFIX, OMITS, EXTRA, old, boot, budget, draw, assignments, rare
from switch48_method import CONTROLS, models, radius

SEEDS = dict(fresh=20300611,confirm=20300621)
TAIL = dict(fresh=20300631,confirm=20300641)
HOLDOUT = 'block_01'
ABLATIONS = ('margin_only','linear')
LOCK = {
    'src/rank48_method.py': '8719f219c432502ac20c183aa4a212bae5d9bc3865e6601907c05a92ef913436',
    'validation/RANK48_PLAN.md': '913fde46f7ba81b96c4d0cf0896709af5076fe72334bdce133dfa3bbcbdabb5b',
    'src/switch48_study.py': '18ad7a682819cf4a61b6e786054ed1a952b89674edf8d7a60517fb5e88b45e8a',
    'src/switch48_report.py': 'e9d66f8dd8233498321795ba15768bcd342adf981e496d600bc895d0964b9407',
    'results/switch48/diagnosis.csv': '43aecc8777c0594a3986bb04644c947965093f5c29c59ee73e0b1714a4ce8048',
    'results/switch48/complete.csv': '08a25b5851e65c639ae1d430002ed5cc869524d9fd4e27802d230747140b5c71',
    'results/switch48/sensitivity.csv': '7e99daac66cc8fc6b71b865ebcb833c25147d69c18784b9c9e0da624452f8e8c',
}


def verify():
    base.verify()
    for path,digest in LOCK.items():
        base.study.taltech.check_hash(boot.ROOT/path,digest)


def write(name,rows):
    rule.OUT.mkdir(exist_ok=True)
    (rule.OUT/(name+'.csv')).write_bytes(base.study.taltech.csv_bytes(rows))


def decisions(x,t,source,omits,ablate):
    """Only observations and preselected source fits reach the selectors."""
    params = models()[source]
    coef = np.array([[params[o][m] for m in CONTROLS] for o in omits])
    ix = np.flatnonzero(coef.any(axis=(0,1)))
    if set(ix)&{1,2,3} or set(rule.SCALE)&{1,2,3}:
        raise ValueError('Cannot reuse a target-dependent profile.')
    shifts = coef[:,:,ix]@x[:,ix].T
    half = radius(x.T,PREFIX[t])
    score = rule.direction(x.T)
    before = rule.previous.direction(x.T)
    if ablate:
        linear = rule.direction(x.T,False)
    for i,o in enumerate(omits):
        blend,reg = shifts[i]
        d = blend-reg
        skew = coef[i,0,61]
        picks = [rule.previous.choose(d,before,half,skew),rule.choose(d,score,half,skew)]
        if ablate and o=='none':
            picks.extend([rule.choose(d,before,half,skew),rule.choose(d,linear,half,skew)])
        yield o,blend,reg,picks,half


def moments(med_error,blend,reg,picks,half,training):
    # Truth enters only here. Each mask is fixed before either error is known.
    b,r = med_error+blend,med_error+reg
    before = np.where(picks[0],b,r)
    if not training:
        oracle = np.minimum(abs(b),abs(r))
        ties = abs(b)==abs(r)
        correct = abs(b)<abs(r)
        valid = np.isfinite(b)&np.isfinite(r)&np.isfinite(half)&(half>0)
    for i,pick in enumerate(picks):
        e = np.where(pick,b,r)
        vals = [e,e*e]
        if not training:
            diff = e-before
            vals.extend([2*half,valid&(abs(e)<=half),~valid,pick,(pick==correct)&~ties,ties,
                         abs(e),abs(e)-oracle,abs(e)<abs(before),abs(e)>abs(before),pick!=picks[0],
                         diff**2,(diff*(e+before))**2,(abs(e)-abs(before))**2,
                         abs(r)<abs(b),abs(b)<abs(r)])
        yield i,vals


def summarize(panel,window,frame,med,x,stops,conditional=False):
    """Targets sharing a reservation have identical active features and different strata."""
    t = next(iter(stops))
    opposite, = [p for p in PANELS if p!=panel]
    first = window==HOLDOUT
    if len({PREFIX[k] for k in stops})!=1:
        raise ValueError('Reservation mismatch.')
    shared = []
    if conditional:
        shared.append(([.5],48,None))
    elif window in EXTRA or first:
        shared.append((list(stops),'all',None))
    else:
        shared.append((list(stops),'all',None))
        for target,ns in stops.items():
            for k,mask in old.study.old.strata(ns):
                if k!='all' and (target,k)!=(.5,48):
                    shared.append(([target],k,np.flatnonzero(mask)))
    for source in ([opposite] if first else [opposite,panel]):
        training = source==panel
        omits = ['none'] if first else [o for o in OMITS if not training or o!=window]
        for o,blend,reg,picks,half in decisions(x,t,source,omits,not training and not first):
            for i,values in moments(med-frame.mean(),blend,reg,picks,half,training):
                for targets,k,mask in shared:
                    if training and window not in EXTRA and k in ('all','early'):
                        continue
                    if mask is None:
                        row = (len(med),*(v.sum() for v in values))
                    else:
                        row = (len(mask),*(v[mask].sum() for v in values))
                    for target in targets:
                        ident = panel+'_'+window,target,k,(rule.METHODS+ABLATIONS)[i],o,source
                        yield ident,row


def scores(panel,w,f,boards,x,v,stops,conditional=False):
    for n in sorted(set(PREFIX[t] for t in stops)):
        subset = {t:ns for t,ns in stops.items() if PREFIX[t]==n}
        t = next(iter(subset))
        med,features = base.profiles(panel,w,f,boards,x,v,t,subset[t])
        yield from summarize(panel,w,f,med,features,subset,conditional)


def batch(job):
    panel,sample,j = job
    seed = SEEDS[sample]*100+j
    boards,cols = draw(panel,seed,100000)
    rows,costs = [],[]
    for window in (old.WINDOWS if j<6 else (*EXTRA,HOLDOUT)):
        f,x,v,stops = assignments(panel,window,boards,cols)
        rows.extend(scores(panel,window,f,boards,x,v,stops))
        if j<6:
            for t,ns in stops.items():
                bills = list(base.invoices(panel,window,seed,sample+'-'+str(j),t,ns,cols))
                costs.extend(r for r in bills if r['method'] in ('fixed46','balanced','switch'))
                ref = next(r for r in bills if r['method']=='switch')
                costs.append(dict(ref,method='rank'))
    return rows,costs


def tail(exe,panel,sample):
    seed = TAIL[sample]*10+old.PANELS.index(panel)
    result = subprocess.run([exe,str(seed),str(rare.COUNT+32)],input=rare.payload(panel),
                            stdout=subprocess.PIPE,check=True)
    records = np.frombuffer(result.stdout,dtype=rare.RECORD)
    lookup = np.full(512,-1,dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    rows,totals = [],[]
    for j,w in enumerate(old.WINDOWS):
        part = records[records['window']==j]
        boards,perms = part['ids'],part['perm']
        if (len(part)!=rare.COUNT+32 or np.any(np.diff(np.sort(boards,axis=1),axis=1)==0)
                or np.any(np.sort(perms,axis=1)!=np.arange(9))):
            raise ValueError('Invalid conditional allocation.')
        mask = budget.BITS[perms[:,boot.BLOCK]].sum(2)
        f,x,v,stops = assignments(panel,w,boards,np.tile(lookup[mask],(1,4)))
        ids = np.flatnonzero(stops[.5]==48)[:rare.COUNT]
        if len(ids)!=rare.COUNT:
            raise ValueError('Insufficient conditional draws.')
        rows.extend(scores(panel,w,f,boards[ids],x[ids],v,{.5:stops[.5][ids]},True))
        totals.append(dict(panel=panel+'_'+w,sample=sample,proposed=int(part['attempt'][ids[-1]]),
                           retained=len(ids)))
    return rows,totals


def merge(records,sample):
    blocks = defaultdict(list)
    for key,values in records:
        blocks[key].append(values)
    for (name,t,stop,m,omit,source),parts in blocks.items():
        expected = (1 if t==.5 and stop==48 else 6)*(2 if sample=='pooled' else 1)
        if len(parts)!=expected:
            raise ValueError('Incomplete allocation batches.')
        n,total,squares,*other = [fsum(col) for col in zip(*parts,strict=True)]
        row = dict(sample=sample,panel=name,target=t,stop=stop,method=m,omitted=omit,
                   training=source,trials=int(n),bias_pp=total/n,rmse_pp=sqrt(squares/n))
        if name[:7]!=source:
            (width,hits,invalid,picks,correct,ties,ae,regret,won,lost,changed,d2,q2,a2,
             reg,blend) = other
            family = 8 if name[8:]==HOLDOUT else (176 if omit=='none' else 1760)
            z = NormalDist().inv_cdf(1-.05/family)
            p = hits/n
            low = (p+z*z/(2*n)-z*sqrt((p*(1-p)+z*z/(4*n))/n))/(1+z*z/n)
            row.update(hits=int(hits),invalid=int(invalid),width_pp=width/n,
                       coverage_pct=100*p,simultaneous_low_pct=100*low,
                       blend_count=int(picks),closer=int(correct),tied=int(ties),
                       accuracy_pct=100*(correct+.5*ties)/n,mae_pp=ae/n,regret_pp=regret/n,
                       won=int(won),lost=int(lost),changed=int(changed),same_error=int(n-won-lost),
                       diff_second=d2/n,mse_diff_second=q2/n,mae_diff_second=a2/n,
                       regularized_closer=int(reg),blend_closer=int(blend))
        yield row


def run(workers):
    verify()
    streams = {s:[] for s in SEEDS}
    costs,totals = [],[]
    with TemporaryDirectory() as tmp, ProcessPoolExecutor(max_workers=workers) as pool:
        exe = rare.build(tmp)
        tails = [(s,pool.submit(tail,exe,p,s)) for p in PANELS for s in SEEDS]
        jobs = [(p,s,j) for j in range(12) for p in PANELS for s in SEEDS]
        for (_,s,_),(rows,bills) in zip(jobs,pool.map(batch,jobs),strict=True):
            streams[s].extend(rows)
            costs.extend(bills)
        for s,future in tails:
            rows,proposals = future.result()
            streams[s].extend(rows)
            totals.extend(proposals)
    data = [r for s in streams for r in merge(streams[s],s)]
    data.extend(merge(streams['fresh']+streams['confirm'],'pooled'))
    write('training',[r for r in data if 'hits' not in r])
    data = [r for r in data if 'hits' in r]
    first = [r for r in data if r['panel'][8:]==HOLDOUT]
    data = [r for r in data if r['panel'][8:]!=HOLDOUT]
    if len(first)!=3*8*2 or len(data)!=3*176*(4+2*(len(OMITS)-1)):
        raise ValueError('Unexpected held-out cells.')
    write('holdout',first)
    write('complete',[r for r in data if r['omitted']=='none'])
    write('deletion',[r for r in data if r['omitted']!='none'])
    write('cost',costs)
    write('proposals',totals)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args().workers)
