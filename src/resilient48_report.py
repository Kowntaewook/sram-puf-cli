"""Audit original XMC losses and summarize matched allocations and deletion refits."""
from collections import defaultdict
from statistics import fmean, NormalDist

import paired48_report as prior
from paired48_report import key, bounds, display
from resilient48_method import OUT

PAIRS = (('blend_transfer','regularized'),('paired_year','joint_shared'))
FOCUS = ('transfer11','shared7')


def read(name):
    return prior.prior.read(name,OUT)


def historical():
    """Keep the historical comparisons in their original direction."""
    blend = {(key(r),r['method']):r for r in prior.read('blend') if r['sample']=='pooled'}
    shared = {(key(r),r['method']):r for r in prior.read('xmc')+prior.read('extra') if r['sample']=='pooled'}
    ref = prior.focus_keys()
    z = NormalDist().inv_cdf(1-.05/(2*176))
    for group,bank,base,method in [('transfer11',blend,'fold_buffered','blend_transfer'),
                                    ('shared7',shared,'fold_year','paired_year')]:
        for k,m in bank:
            if m!=method:
                continue
            a,b = bank[k,base],bank[k,m]
            if abs(b['bias_pp'])<=abs(a['bias_pp']):
                continue
            if group=='transfer11' and b['rmse_pp']<=a['rmse_pp']:
                continue
            if group=='shared7' and k not in ref['shared46']:
                continue
            db = b['bias_pp']**2-a['bias_pp']**2
            dm = b['rmse_pp']**2-a['rmse_pp']**2
            lo,hi = bounds(a,b)
            yield dict(group=group,panel=k[0],target=k[1],stop=k[2],method=method,reference=base,
                       previous_bias=a['bias_pp'],bias_pp=b['bias_pp'],previous_rmse=a['rmse_pp'],
                       rmse_pp=b['rmse_pp'],bias_squared_change=db,variance_change=dm-db,
                       mse_change=dm,abs_increase_pp=abs(b['bias_pp'])-abs(a['bias_pp']),
                       increase_lower_pp=-hi,increase_upper_pp=-lo,
                       mse_lower=dm-z*b['mse_delta_mcse'],mse_upper=dm+z*b['mse_delta_mcse'])


def cancellation():
    rows = [r for r in prior.read('ordinary') if r['sample']=='pooled' and r['panel']=='XMC2015_block_08'
            and r['target']==.4 and r['method'] in ('paired_year','fold_year')]
    bank = {(r['stop'],r['method']):r for r in rows}
    for aggregate,stops in [('all',(24,36,48)),('early',(24,36))]:
        for k in stops:
            a,b = [bank[k,m] for m in ('fold_year','paired_year')]
            weight = a['trials']/bank[aggregate,'fold_year']['trials']
            yield dict(aggregate=aggregate,stop=k,weight=weight,previous_bias=a['bias_pp'],
                       bias_pp=b['bias_pp'],contribution_pp=weight*(b['bias_pp']-a['bias_pp']))


def groups():
    names = prior.focus_keys()
    hist = list(historical())
    for g,n in zip(FOCUS,(11,7),strict=True):
        names[g] = {key(r) for r in hist if r['group']==g}
        if len(names[g])!=n:
            raise ValueError('Historical groups changed.')
    for r in prior.prev.read('historical'):
        panel,t,k = key(r)
        labels = ['total',panel[:7]]
        if isinstance(k,int) or r['source']=='extra':
            labels.append('core128')
        if r['source']=='conditional':
            labels.append('rare')
        for flag in ('prior14','prior22'):
            if r[flag]:
                labels.append(flag)
        for label in labels:
            names.setdefault(label,set()).add((panel,t,k))
    return names


def by_cell(rows,sample):
    bank = defaultdict(dict)
    for r in rows:
        if r['sample']==sample:
            k = r['omitted'],*key(r)
            if r['method'] in bank[k]:
                raise ValueError('Duplicate paired observation.')
            bank[k][r['method']] = r
    return bank


def diagnosis(rows,names):
    z = NormalDist().inv_cdf(1-.05/(2*176))
    for (_,p,t,k),block in by_cell(rows,'pooled').items():
        for g,(ref,m) in zip(FOCUS,PAIRS,strict=True):
            a,b = block[ref],block[m]
            lo,hi = bounds(a,b)
            yield dict(panel=p,target=t,stop=k,group=g if (p,t,k) in names[g] else 'other',
                       method=m,reference=ref,previous_bias=a['bias_pp'],bias_pp=b['bias_pp'],
                       previous_rmse=a['rmse_pp'],rmse_pp=b['rmse_pp'],
                       abs_gain_pp=abs(a['bias_pp'])-abs(b['bias_pp']),gain_lower_pp=lo,gain_upper_pp=hi,
                       rmse_gain_pp=a['rmse_pp']-b['rmse_pp'],mse_gain_lower=-b['mse_delta']-z*b['mse_delta_mcse'],
                       mse_gain_upper=-b['mse_delta']+z*b['mse_delta_mcse'],
                       previous_width_pp=a['width_pp'],width_pp=b['width_pp'],coverage_pct=b['coverage_pct'],
                       center_only_pct=100*b['cross_hits']/b['trials'],width_only_pct=100*a['cross_hits']/a['trials'])


def summary(data,deleted=False):
    names = groups()
    for sample in ('fresh','confirm','pooled'):
        bank = by_cell(data,sample)
        omits = sorted({k[0] for k in bank})
        expected = sorted({p[8:] for p,t,k in names['total']}) if deleted else ['none']
        if omits!=expected:
            raise ValueError('Expected complete omission schedule.')
        methods = set(PAIRS[0] if deleted else PAIRS[0]+PAIRS[1])
        if any(set(block)!=methods for block in bank.values()):
            raise ValueError('Incomplete method comparison.')
        for o in omits:
            if {k[1:] for k in bank if k[0]==o}!=names['total']:
                raise ValueError('Unexpected replay population.')
        for o in (['any',*omits] if deleted else omits):
            for group,keys in names.items():
                block = [m for k,m in bank.items() if k[1:] in keys and o in ('any',k[0])]
                for pair in (PAIRS[:1] if deleted else PAIRS):
                    ref = pair[0]
                    for method in pair:
                        rows = [m[method] for m in block]
                        bias = [abs(m[method]['bias_pp'])<abs(m[ref]['bias_pp']) for m in block]
                        rmse = [m[method]['rmse_pp']<m[ref]['rmse_pp'] for m in block]
                        worse = sum(abs(m[method]['bias_pp'])>abs(m[ref]['bias_pp']) and
                                    m[method]['rmse_pp']>m[ref]['rmse_pp'] for m in block)
                        yield dict(sample=sample,group=group,omitted=o,method=method,cells=len(rows),
                                   abs_bias_pp=fmean(abs(r['bias_pp']) for r in rows),
                                   rmse_pp=fmean(r['rmse_pp'] for r in rows),
                                   width_pp=fmean(r['width_pp'] for r in rows),
                                   coverage_mean=fmean(r['coverage_pct'] for r in rows),
                                   coverage_min=min(r['coverage_pct'] for r in rows),
                                   simultaneous_min=min(r['simultaneous_low_pct'] for r in rows),
                                   observed95=sum(r['coverage_pct']>=95 for r in rows),
                                   simultaneous95=sum(r['simultaneous_low_pct']>=95 for r in rows),
                                   invalid=sum(r['invalid'] for r in rows),
                                   bias_better=sum(bias),rmse_better=sum(rmse),
                                   both=sum(a and b for a,b in zip(bias,rmse,strict=True)),both_worse=worse)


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
    from resilient48_audit import write
    data = read('complete')
    write('historical',list(historical()))
    write('cancellation',list(cancellation()))
    write('summary',list(summary(data)))
    write('omissions',list(summary(read('deletion'),True)))
    write('diagnosis',list(diagnosis(data,groups())))
    write('budget',list(budgets()))
