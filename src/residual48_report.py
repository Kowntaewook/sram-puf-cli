"""Paired XMC changes and attribution of the previous gap by source window."""
from collections import defaultdict
from functools import cache
from math import sqrt
from statistics import fmean, NormalDist

import rank48_report as prev
from rank48_report import by_cell, counts, key, display, load_csv, bias_bounds
from residual48_method import OUT, METHODS, PANELS, models


def read(name,refined=False):
    return load_csv(name,OUT/'refined' if refined else OUT)


@cache
def groups():
    names = prev.groups()
    rows = [r for r in prev.read('diagnosis') if r['family']=='complete']
    four = {key(r) for r in rows if max(r['abs_gain_pp'],r['rmse_gain_pp'])<0}
    wins = {key(r) for r in rows if min(r['abs_gain_pp'],r['rmse_gain_pp'])>0}
    if len(four)!=4 or len(wins)!=106 or len(rows)!=176:
        raise ValueError('The previous comparison changed.')
    return dict(total=names['total'],loss4=four,other172=names['total']-four,prior106=wins,
                **{g:names[g] for g in ('remaining9','new29','loss56','prior91',
                                       'core128','rare',*PANELS)})


def historical():
    full = by_cell(prev.read('complete'),'pooled')
    drop = by_cell(prev.read('deletion'),'pooled')
    for k in sorted(groups()['loss4']):
        cells = full['none',*k]
        a,b = cells['switch'],cells['rank']
        n = b['trials']
        dm = b['rmse_pp']**2-a['rmse_pp']**2
        db = b['bias_pp']**2-a['bias_pp']**2
        affected = [m for ident,m in drop.items() if ident[1:]==k]
        yield dict(panel=k[0],target=k[1],stop=k[2],trials=n,
                   previous_bias=a['bias_pp'],bias_pp=b['bias_pp'],previous_rmse=a['rmse_pp'],
                   rmse_pp=b['rmse_pp'],variance_change=dm-db,bias_squared_change=db,mse_change=dm,
                   previous_blend_pct=100*a['blend_count']/n,blend_pct=100*b['blend_count']/n,
                   changed=b['changed'],won=b['won'],lost=b['lost'],
                   change_shift_pp=(b['bias_pp']-a['bias_pp'])*n/b['changed'],
                   deletions_worse=counts(affected,'rank','switch')[1],
                   **{m+'_accuracy':r['accuracy_pct'] for m,r in cells.items()})


def historical_gap():
    """Allocate absolute RMSE gap changes across retained source and evaluation keys."""
    core = groups()['core128']
    train = by_cell(prev.read('training'),'pooled')
    test = by_cell(prev.read('deletion'),'pooled')
    refs = {(r['training'],r['omitted'],r['method']):r for r in prev.read('sensitivity')}
    for source in PANELS:
        for o in models()[source]:
            if o=='none':
                continue
            a,b = (refs[source,o,m] for m in ('switch','rank'))
            d0,d1 = (r['train_rmse']-r['eval_rmse'] for r in (a,b))
            slope = (abs(d1)-abs(d0))/(d1-d0) if d1!=d0 else (1. if d0>=0 else -1.)
            for branch,bank,num,sign in [('train',train,a['cells'],1),('eval',test,64,-1)]:
                parts = defaultdict(list)
                for k in sorted(core,key=str):
                    if (o,*k) not in bank:
                        continue
                    m = bank[o,*k]
                    if m['rank']['training']==source:
                        parts[k[0]].append(m['rank']['rmse_pp']-m['switch']['rmse_pp'])
                if sum(map(len,parts.values()))!=num:
                    raise ValueError('Unmatched previous source keys.')
                for p,delta in parts.items():
                    yield dict(training=source,omitted=o,panel=p,branch=branch,cells=len(delta),total=num,
                               previous_gap=abs(d0),gap=abs(d1),gap_change=abs(d1)-abs(d0),
                               rmse_change=sum(delta)/num,contribution_pp=slope*sign*sum(delta)/num)


def diagnosis(rows,family):
    size = {'complete':176,'deletion':1760,'holdout':8}[family]
    bank = by_cell(rows,'pooled')
    if len(bank)!=size:
        raise ValueError('Incomplete paired comparison.')
    z = NormalDist().inv_cdf(1-.05/(2*size))
    zb = NormalDist().inv_cdf(1-.05/(4*size))
    for (o,p,t,k),block in bank.items():
        a,b = (block[m] for m in METHODS)
        n = b['trials']
        lo,hi = bias_bounds(a,b,zb)
        dm = a['rmse_pp']**2-b['rmse_pp']**2
        radius = z*sqrt(max(0.,b['mse_diff_second']-dm**2)/(n-1))
        yield dict(family=family,panel=p,target=t,stop=k,training=b['training'],omitted=o,
                   trials=n,previous_bias=a['bias_pp'],bias_pp=b['bias_pp'],
                   previous_rmse=a['rmse_pp'],rmse_pp=b['rmse_pp'],coverage_pct=b['coverage_pct'],
                   abs_gain_pp=abs(a['bias_pp'])-abs(b['bias_pp']),gain_lower_pp=lo,gain_upper_pp=hi,
                   rmse_gain_pp=a['rmse_pp']-b['rmse_pp'],mse_gain_lower=dm-radius,mse_gain_upper=dm+radius)


def summary(data,family):
    temporal = family=='holdout'
    deleted = family=='deletion'
    if temporal:
        keys = {(p+'_block_01',t,'all') for p in PANELS for t in (.2,.3,.4,.5)}
        names = dict(total=keys,**{p:{k for k in keys if k[0][:7]==p} for p in PANELS})
    else:
        names = groups()
    methods = METHODS
    for sample in ('fresh','confirm','pooled'):
        bank = by_cell(data,sample)
        omits = sorted({k[0] for k in bank})
        expected = sorted({p[8:] for p,t,k in names['total']}) if deleted else ['none']
        if omits!=expected or any(set(m)!=set(methods) for m in bank.values()):
            raise ValueError('Incomplete paired replay.')
        for o in omits:
            if {k[1:] for k in bank if k[0]==o}!=names['total']:
                raise ValueError('Unexpected replay population.')
        for o in (['any',*omits] if deleted else omits):
            for group,keys in names.items():
                block = [m for k,m in bank.items() if k[1:] in keys and o in ('any',k[0])]
                for method in methods:
                    rows = [m[method] for m in block]
                    wins,losses = counts(block,method,'protected')
                    yield dict(sample=sample,group=group,omitted=o,method=method,cells=len(rows),
                               abs_bias_pp=fmean(abs(r['bias_pp']) for r in rows),
                               rmse_pp=fmean(r['rmse_pp'] for r in rows),
                               width_pp=fmean(r['width_pp'] for r in rows),
                               coverage_mean=fmean(r['coverage_pct'] for r in rows),
                               coverage_min=min(r['coverage_pct'] for r in rows),
                               simultaneous_min=min(r['simultaneous_low_pct'] for r in rows),
                               observed95=sum(r['coverage_pct']>=95 for r in rows),
                               simultaneous95=sum(r['simultaneous_low_pct']>=95 for r in rows),
                               invalid=sum(r['invalid'] for r in rows),both=wins,both_worse=losses)


def sensitivity(data,refined=False):
    """Use only keys included in the source refit. Always score the opposite 64 core keys."""
    core = groups()['core128']
    train = by_cell(read('training',refined),'pooled')
    test = by_cell(data,'pooled')
    for source in PANELS:
        for o,params in models()[source].items():
            src = {k for k in core if k[0][:7]==source and k[0][8:]!=o}
            dst = {k for k in core if k[0][:7]!=source}
            if {k[1:] for k in train if k[0]==o and k[1][:7]==source}!=src or len(dst)!=64:
                raise ValueError('Incorrect training split.')
            for m in METHODS:
                def errors(bank,keys):
                    rows = [bank[(o,*k)][m] for k in sorted(keys,key=str)]
                    if any(r['training']!=source for r in rows):
                        raise ValueError('Incorrect source.')
                    return fmean(abs(r['bias_pp']) for r in rows),fmean(r['rmse_pp'] for r in rows)
                a,b = errors(train,src)
                c,d = errors(test,dst)
                yield dict(training=source,omitted=o,method=m,cells=len(src),
                           blend_skew=params['blend_transfer'][61],train_bias=a,train_rmse=b,
                           eval_bias=c,eval_rmse=d,gap_bias=abs(a-c),gap_rmse=abs(b-d))


def budgets(refined=False):
    groups = defaultdict(list)
    for r in read('cost',refined):
        groups[r['panel'][:7], r['method']].append(r)
    for (p, m), block in groups.items():
        n = sum(r['trials'] for r in block)
        yield dict(panel=p, method=m, trials=n, unit=block[0]['unit'],
                   peak=max(r['peak'] for r in block),
                   **{k: sum(r[k]*r['trials'] for r in block)/n
                      for k in ('boards','cycles','records','cost','added')})


if __name__=='__main__':
    import argparse
    from functools import partial
    from residual48_study import write
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refined',action='store_true')
    refined = parser.parse_args().refined
    save = partial(write,folder=OUT/'refined' if refined else OUT)
    data = {name:read(name,refined) for name in ('complete','deletion','holdout')}
    if not refined:
        save('historical',list(historical()))
        save('historical_gap',list(historical_gap()))
    save('sensitivity',list(sensitivity(data['complete']+data['deletion'],refined)))
    for name,family in zip(('summary','omissions','temporal'),data,strict=True):
        save(name,list(summary(data[family],family)))
    save('diagnosis',[r for f,rows in data.items() for r in diagnosis(rows,f)])
    save('budget',list(budgets(refined)))
