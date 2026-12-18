"""Diagnose the original switch losses and compare matched decisions across source fits."""
from collections import defaultdict
from functools import cache
from math import sqrt
from statistics import fmean, NormalDist

import switch48_report as prev
from balance48_report import read as load_csv
from switch48_report import display, key, by_cell, counts
from rank48_method import OUT, METHODS, PANELS, models


def read(name):
    return load_csv(name,OUT)


def historical():
    """Recover conditional shifts from the old pooled candidate and selector means."""
    data = prev.read('complete')
    pooled = by_cell(data,'pooled')
    banks = [by_cell(data,s) for s in ('fresh','confirm')]
    for r in prev.read('diagnosis'):
        if r['reference']!='regularized' or max(r['abs_gain_pp'],r['rmse_gain_pp'])>=0:
            continue
        ident = 'none',*key(r)
        g = 'remaining9' if r['group']=='loss56' else 'new29'
        def worse(bank,ref):
            a,b = bank[ident][ref],bank[ident]['switch']
            return int(abs(a['bias_pp'])<abs(b['bias_pp']) and a['rmse_pp']<b['rmse_pp'])
        db = r['bias_pp']**2-r['previous_bias']**2
        dm = r['rmse_pp']**2-r['previous_rmse']**2
        blend = pooled[ident]['blend_transfer']
        rate = r['blend_pct']/100
        yield dict(group=g,panel=r['panel'],target=r['target'],stop=r['stop'],training=r['training'],
                   previous_bias=r['previous_bias'],bias_pp=r['bias_pp'],previous_rmse=r['previous_rmse'],
                   rmse_pp=r['rmse_pp'],bias_squared_change=db,variance_change=dm-db,mse_change=dm,
                   blend_pct=r['blend_pct'],worse_than_blend=worse(pooled,'blend_transfer'),
                   selected_shift_pp=(r['bias_pp']-r['previous_bias'])/rate,
                   skipped_shift_pp=(blend['bias_pp']-r['bias_pp'])/(1-rate),
                   streams=sum(worse(bank,'regularized') for bank in banks),
                   bias_increase_low=-r['gain_upper_pp'],mse_increase_low=-r['mse_gain_upper'])


def historical_gap():
    bank = defaultdict(dict)
    for r in prev.read('sensitivity'):
        bank[r['training'],r['omitted']][r['method']] = r
    for (source,o),block in bank.items():
        a,b = block['regularized'],block['switch']
        yield dict(training=source,omitted=o,cells=a['cells'],
                   **{k+'_delta':b[k]-a[k] for k in ('train_bias','eval_bias','gap_bias',
                                                      'train_rmse','eval_rmse','gap_rmse')})


@cache
def groups():
    names = prev.groups()
    data = [r for r in prev.read('diagnosis') if r['reference']=='regularized']
    losses = {key(r) for r in data if max(r['abs_gain_pp'],r['rmse_gain_pp'])<0}
    wins = {key(r) for r in data if min(r['abs_gain_pp'],r['rmse_gain_pp'])>0}
    focus = dict(remaining9=losses&names['loss56'],new29=losses-names['loss56'],
                 other138=names['total']-losses,prior91=wins,prior46=wins&names['loss56'])
    if [len(k) for k in focus.values()]!=[9,29,138,91,46]:
        raise ValueError('Changed historical comparison.')
    return {'total':names['total'],**focus,**names}


def bias_bounds(a,b,z):
    """Bound |bias_switch| - |bias_rank| from a paired sum and difference rectangle."""
    n = a['trials']
    d,s = a['bias_pp']-b['bias_pp'],a['bias_pp']+b['bias_pp']
    se = sqrt(max(0.,b['diff_second']-d*d)/(n-1))
    var = sum(r['rmse_pp']**2-r['bias_pp']**2 for r in (a,b))/(n-1)
    ss = sqrt(max(0.,2*var-se*se))
    corners = [(abs(x+y)-abs(x-y))/2 for x in (d-z*se,d+z*se) for y in (s-z*ss,s+z*ss)]
    return min(corners),max(corners)


def diagnosis(rows,family):
    nkeys = {'complete':176,'deletion':1760,'holdout':8}[family]
    names = groups()
    bank = by_cell(rows,'pooled')
    if len(bank)!=nkeys:
        raise ValueError('Incomplete paired comparison.')
    z = NormalDist().inv_cdf(1-.05/(2*nkeys))
    zb = NormalDist().inv_cdf(1-.05/(4*nkeys))
    for (o,p,t,k),block in bank.items():
        a,b = (block[m] for m in METHODS)
        n = b['trials']
        group = next((g for g in ('remaining9','new29','other138') if (p,t,k) in names[g]),'temporal')
        lo,hi = bias_bounds(a,b,zb)
        dm = a['rmse_pp']**2-b['rmse_pp']**2
        da = a['mae_pp']-b['mae_pp']
        gain = (b['won']-b['lost'])/n
        def radius(second,delta):
            return z*sqrt(max(0.,second-delta**2)/(n-1))
        rm = radius(b['mse_diff_second'],dm)
        ra = radius(b['mae_diff_second'],da)
        rc = radius((b['won']+b['lost'])/n,gain)
        yield dict(family=family,group=group,panel=p,target=t,stop=k,training=b['training'],omitted=o,
                   trials=n,previous_bias=a['bias_pp'],bias_pp=b['bias_pp'],
                   previous_rmse=a['rmse_pp'],rmse_pp=b['rmse_pp'],coverage_pct=b['coverage_pct'],
                   abs_gain_pp=abs(a['bias_pp'])-abs(b['bias_pp']),gain_lower_pp=lo,gain_upper_pp=hi,
                   rmse_gain_pp=a['rmse_pp']-b['rmse_pp'],mse_gain_lower=dm-rm,mse_gain_upper=dm+rm,
                   accuracy_gain_pp=100*gain,accuracy_lower_pp=100*(gain-rc),accuracy_upper_pp=100*(gain+rc),
                   mae_gain_pp=da,mae_lower_pp=da-ra,mae_upper_pp=da+ra,changed=b['changed'],
                   won=b['won'],lost=b['lost'],same_error=b['same_error'])


def summary(data,family):
    temporal = family=='holdout'
    deleted = family=='deletion'
    if temporal:
        keys = {(p+'_block_01',t,'all') for p in PANELS for t in (.2,.3,.4,.5)}
        names = dict(total=keys,**{p:{k for k in keys if k[0][:7]==p} for p in PANELS})
    else:
        names = groups()
    methods = (*METHODS,'margin_only','linear') if family=='complete' else METHODS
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
                    wins,losses = counts(block,method,'switch')
                    def percent(col):
                        return fmean(100*r[col]/r['trials'] for r in rows)
                    yield dict(sample=sample,group=group,omitted=o,method=method,cells=len(rows),
                               accuracy_pct=fmean(r['accuracy_pct'] for r in rows),
                               mae_pp=fmean(r['mae_pp'] for r in rows),
                               regret_pp=fmean(r['regret_pp'] for r in rows),
                               abs_bias_pp=fmean(abs(r['bias_pp']) for r in rows),
                               rmse_pp=fmean(r['rmse_pp'] for r in rows),
                               width_pp=fmean(r['width_pp'] for r in rows),
                               changed_pct=percent('changed'),won_pct=percent('won'),lost_pct=percent('lost'),
                               blend_pct=percent('blend_count'),tied_pct=percent('tied'),
                               coverage_mean=fmean(r['coverage_pct'] for r in rows),
                               coverage_min=min(r['coverage_pct'] for r in rows),
                               simultaneous_min=min(r['simultaneous_low_pct'] for r in rows),
                               observed95=sum(r['coverage_pct']>=95 for r in rows),
                               simultaneous95=sum(r['simultaneous_low_pct']>=95 for r in rows),
                               invalid=sum(r['invalid'] for r in rows),both=wins,both_worse=losses)


def sensitivity(data):
    """Use only keys included in the source refit. Always score the opposite 64 core keys."""
    core = groups()['core128']
    train = by_cell(read('training'),'pooled')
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


def budgets():
    groups = defaultdict(list)
    for r in read('cost'):
        groups[r['panel'][:7], r['method']].append(r)
    for (p, m), block in groups.items():
        n = sum(r['trials'] for r in block)
        yield dict(panel=p, method=m, trials=n, unit=block[0]['unit'],
                   peak=max(r['peak'] for r in block),
                   **{k: sum(r[k]*r['trials'] for r in block)/n
                      for k in ('boards','cycles','records','cost','added')})


if __name__=='__main__':
    from rank48_study import write
    data = {name:read(name) for name in ('complete','deletion','holdout')}
    write('historical',list(historical()))
    write('historical_gap',list(historical_gap()))
    write('sensitivity',list(sensitivity(data['complete']+data['deletion'])))
    for name,family in zip(('summary','omissions','temporal'),data,strict=True):
        write(name,list(summary(data[family],family)))
    write('diagnosis',[r for f,rows in data.items() for r in diagnosis(rows,f)])
    write('budget',list(budgets()))
