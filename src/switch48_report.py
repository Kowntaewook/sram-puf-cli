"""Reconstruct the 56 original losses and compare allocation-level XMC choices."""
from collections import defaultdict
from math import sqrt
from statistics import fmean, NormalDist

import resilient48_report as prev
from resilient48_report import bounds, display, key, by_cell
from switch48_method import OUT, CONTROLS, METHODS, PANELS, models


def read(name):
    return prev.prior.prior.read(name,OUT)


def historical():
    parts = {key(r):r for r in prev.read('ablation')}
    rows = prev.read('complete')
    banks = [by_cell(rows,s) for s in ('fresh','confirm')]
    for r in prev.read('diagnosis'):
        if r['method']!='regularized' or r['abs_gain_pp']>=0 or r['rmse_gain_pp']>=0:
            continue
        k = key(r)
        def joint(bank):
            a,b = [bank[('none',*k)][m] for m in CONTROLS]
            return int(abs(a['bias_pp'])<abs(b['bias_pp']) and a['rmse_pp']<b['rmse_pp'])
        db = r['bias_pp']**2-r['previous_bias']**2
        dm = r['rmse_pp']**2-r['previous_rmse']**2
        yield dict(panel=k[0],target=k[1],stop=k[2],previous_bias=r['previous_bias'],
                   bias_pp=r['bias_pp'],previous_rmse=r['previous_rmse'],rmse_pp=r['rmse_pp'],
                   bias_squared_change=db,variance_change=dm-db,mse_change=dm,
                   crossing=int(r['bias_pp']*r['previous_bias']<0),streams=sum(map(joint,banks)),
                   bias_increase_low=-r['gain_upper_pp'],mse_increase_low=-r['mse_gain_upper'],
                   **{c:parts[k]['candidate_'+c] for c in ('shift','location','skew','tails','bounded')})


def groups():
    names = prev.groups()
    names['loss56'] = {key(r) for r in historical()}
    names['other120'] = names['total']-names['loss56']
    if len(names['loss56'])!=56 or len(names['other120'])!=120:
        raise ValueError('The historical comparison changed.')
    return {g:names[g] for g in ('total','loss56','other120',*PANELS,'transfer11','transfer28',
                                'prior22','rare','core128')}


def diagnosis(rows):
    focus = groups()['loss56']
    z = NormalDist().inv_cdf(1-.05/(2*176))
    for (_,p,t,k),bank in by_cell(rows,'pooled').items():
        b = bank['switch']
        for ref in CONTROLS:
            a = bank[ref]
            n = a['trials']
            delta = a['bias_pp']-b['bias_pp']
            dm = a['rmse_pp']**2-b['rmse_pp']**2
            se = sqrt(max(0.,a['switch_diff_second']-delta**2)/(n-1))
            sm = sqrt(max(0.,a['switch_mse_diff_second']-dm**2)/(n-1))
            lo,hi = bounds(a,dict(b,bias_delta_mcse_pp=se))
            yield dict(panel=p,target=t,stop=k,reference=ref,training=b['training'],
                       group='loss56' if (p,t,k) in focus else 'other120',trials=n,
                       blend_pct=100*b['blend_count']/n,previous_bias=a['bias_pp'],bias_pp=b['bias_pp'],
                       previous_rmse=a['rmse_pp'],rmse_pp=b['rmse_pp'],coverage_pct=b['coverage_pct'],
                       abs_gain_pp=abs(a['bias_pp'])-abs(b['bias_pp']),gain_lower_pp=lo,gain_upper_pp=hi,
                       rmse_gain_pp=a['rmse_pp']-b['rmse_pp'],mse_gain_lower=dm-z*sm,mse_gain_upper=dm+z*sm)


def counts(block,method,ref):
    data = [(abs(m[ref]['bias_pp'])-abs(m[method]['bias_pp']),
             m[ref]['rmse_pp']-m[method]['rmse_pp']) for m in block]
    return sum(x>0 and y>0 for x,y in data),sum(x<0 and y<0 for x,y in data)


def summary(data,deleted=False):
    names = groups()
    for sample in ('fresh','confirm','pooled'):
        bank = by_cell(data,sample)
        omits = sorted({k[0] for k in bank})
        expected = sorted({p[8:] for p,t,k in names['total']}) if deleted else ['none']
        if omits!=expected or any(set(m)!=set(METHODS) for m in bank.values()):
            raise ValueError('Incomplete paired replay.')
        for o in omits:
            if {k[1:] for k in bank if k[0]==o}!=names['total']:
                raise ValueError('Unexpected replay population.')
        for o in (['any',*omits] if deleted else omits):
            for group,keys in names.items():
                block = [m for k,m in bank.items() if k[1:] in keys and o in ('any',k[0])]
                for method in METHODS:
                    rows = [m[method] for m in block]
                    wins,losses = counts(block,method,'regularized')
                    old_wins,old_losses = counts(block,method,'blend_transfer')
                    yield dict(sample=sample,group=group,omitted=o,method=method,cells=len(rows),
                               abs_bias_pp=fmean(abs(r['bias_pp']) for r in rows),
                               rmse_pp=fmean(r['rmse_pp'] for r in rows),
                               width_pp=fmean(r['width_pp'] for r in rows),
                               blend_pct=fmean(100*r['blend_count']/r['trials'] for r in rows),
                               coverage_mean=fmean(r['coverage_pct'] for r in rows),
                               coverage_min=min(r['coverage_pct'] for r in rows),
                               simultaneous_min=min(r['simultaneous_low_pct'] for r in rows),
                               observed95=sum(r['coverage_pct']>=95 for r in rows),
                               simultaneous95=sum(r['simultaneous_low_pct']>=95 for r in rows),
                               invalid=sum(r['invalid'] for r in rows),
                               both=wins,both_worse=losses,vs_blend_both=old_wins,vs_blend_worse=old_losses)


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
            for m in METHODS[:3]:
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
    from switch48_study import write
    data = read('complete')
    write('historical',list(historical()))
    write('sensitivity',list(sensitivity(data+read('deletion'))))
    write('summary',list(summary(data)))
    write('omissions',list(summary(read('deletion'),True)))
    write('diagnosis',list(diagnosis(data)))
    write('budget',list(budgets()))
