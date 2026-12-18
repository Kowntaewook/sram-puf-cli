"""Compare both source-only candidates on the follow-up streams."""
from collections import defaultdict
from statistics import fmean, NormalDist

import paired48_report as primary

METHODS = ('fold_buffered','paired_transfer','blend_transfer')


def tags():
    flags = primary.focus_keys()
    flags['new28'] = {primary.key(r) for r in primary.read('diagnosis')
                      if r['method']=='paired_transfer' and r['abs_gain_pp']<0 and r['rmse_gain_pp']<0}
    if len(flags['new28'])!=28 or flags['new28'] & flags['transfer28']:
        raise ValueError('Transfer groups changed.')
    groups = {}
    for r in primary.prev.read('historical'):
        key = primary.key(r)
        labels = ['total',r['panel'][:7]]
        labels += [name for name,keys in flags.items() if key in keys]
        if r['focus']:
            labels.append('seven')
        if r['prior22']:
            labels.append('prior22')
        if r['source']=='extra' or isinstance(r['stop'],int):
            labels.append('core128')
        if r['source']=='conditional':
            labels.append('rare')
        if r['window02']:
            labels.append('window02')
        groups[key] = labels
    return groups


def summary(rows):
    flags = tags()
    z = NormalDist().inv_cdf(1-.05/(2*176))
    for sample in ('fresh','confirm','pooled'):
        cells = defaultdict(dict)
        for r in rows:
            if r['sample']==sample:
                bank = cells[primary.key(r)]
                if r['method'] in bank:
                    raise ValueError('Duplicate comparison.')
                bank[r['method']] = r
        if cells.keys()!=flags.keys() or any(set(x)!=set(METHODS) for x in cells.values()):
            raise ValueError('Incomplete follow-up.')
        groups = defaultdict(list)
        for k,bank in cells.items():
            for label in flags[k]:
                groups[label].append(bank)
        for label,group in groups.items():
            for method in METHODS:
                control = METHODS[0]
                block = [x[method] for x in group]
                bounds = [primary.bounds(x[control],x[method]) for x in group]
                changes = [(abs(x[method]['bias_pp'])-abs(x[control]['bias_pp']),
                            x[method]['rmse_pp']-x[control]['rmse_pp']) for x in group]
                yield dict(sample=sample,group=label,method=method,reference=control,cells=len(block),
                           abs_bias_pp=fmean(abs(r['bias_pp']) for r in block),
                           rmse_pp=fmean(r['rmse_pp'] for r in block),
                           width_pp=fmean(r['width_pp'] for r in block),
                           coverage_mean=fmean(r['coverage_pct'] for r in block),
                           coverage_min=min(r['coverage_pct'] for r in block),
                           simultaneous_min=min(r['simultaneous_low_pct'] for r in block),
                           observed95=sum(r['observed95'] for r in block),
                           simultaneous95=sum(r['simultaneous95'] for r in block),
                           mean_excess_pp=fmean(max(0.,r['coverage_pct']-95) for r in block),
                           over99=sum(r['coverage_pct']>=99 for r in block),
                           both=sum(x<0 and y<0 for x,y in changes),
                           both_worse=sum(x>0 and y>0 for x,y in changes),
                           bias_better=sum(x<0 for x,y in changes),
                           rmse_better=sum(y<0 for x,y in changes),
                           bias_supported=sum(lo>0 for lo,hi in bounds),
                           mse_supported=sum(r['mse_delta']+z*r['mse_delta_mcse']<0 for r in block),
                           width_better=sum(x[method]['width_pp']<x[control]['width_pp'] for x in group))


def sensitivity(stats):
    """Measure the blended center with the same leave-one-window stress test."""
    import numpy as np
    from paired48_ablation import fit, rule, WINDOWS
    from paired48_blend import blend
    for source in rule.PANELS:
        target = {k:v for k,v in stats.items() if not k[0].startswith(source+'_')}
        test = fit.base.moments(target)
        for omit in ('none',*WINDOWS):
            train = {k:v for k,v in stats.items() if k[0].startswith(source+'_') and k[0][8:]!=omit}
            v = fit.base.moments(train)
            def center(ix,r):
                return fit.base.previous.refit(v,ix,.3,r,np.ones(len(v)))
            b = blend(center(fit.base.SMALL,.001),center(fit.TRANSFER,.0001))
            def metrics(q):
                return abs(q[:,1]@b).mean(),np.sqrt(b@q@b).mean()
            x,y = metrics(v)
            u,w = metrics(test)
            yield dict(training=source,omitted=omit,method='blend_transfer',cells=len(v),
                       train_bias=x,train_rmse=y,eval_bias=u,eval_rmse=w)


if __name__=='__main__':
    from paired48_study import write, verify
    from paired48_ablation import collect
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    write('blend_summary',list(summary(primary.read('blend'))))
    write('blend_sensitivity',list(sensitivity(collect(args.workers))))
