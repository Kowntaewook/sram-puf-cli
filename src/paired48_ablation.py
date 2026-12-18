"""Historical mechanisms and sensitivity to removing a training window."""
import argparse
import numpy as np

import paired48_fit as fit
import paired48_method as rule
import paired48_report as report
from paired48_study import verify, write
from fold48_fit import blend, shared as old_shared
from trim48_fit import collect, WINDOWS


def cell_weights(stats):
    """Reproduce the global fold_year loss before the 70/30 blend."""
    a = fit.base.moments(stats)[:,1]
    before = abs(a@np.r_[1.,rule.guard.old.fallback()])
    after = abs(a@np.r_[1.,rule.guard.fallback()])
    def normalized(d):
        w = (d*d+.0002**2)**(-.65)
        return w/w.mean()
    boost = 1+np.clip(10*(after-before)/(before+.0002),0,3)
    w = (normalized(before)+normalized(after))*boost
    return dict(zip(sorted(stats),zip(boost,w/w.sum()),strict=True))


def audit(stats):
    models = rule.models()
    first = rule.old.models()
    fit_before = blend(stats)
    weights = cell_weights(stats)
    global_fit = old_shared(stats)
    targets = {t:old_shared(stats,t) for t in rule.PREFIX}
    unbounded = {t:fit.shared(stats,t,False) for t in rule.PREFIX}
    no_tails = {p:fit.transfer(stats,p,[1,62,87,88,92]) for p in rule.PANELS}
    flags = report.focus_keys()
    for key in sorted(stats):
        name,t,k = key
        p = name[:7]
        source, = [q for q in rule.PANELS if q!=p]
        v = stats[key]/stats[key][1,1]
        boost,weight = weights[key]
        b = first[source]
        c = models[source]
        fields = dict(legacy=b['legacy'],fold=b['small'],paired=c,no_tails=no_tails[source],
                      fold_in=first[p]['small'],paired_in=models[p],guard=rule.guard.fallback(),
                      common=global_fit,target_only=targets[t],fold_year=fit_before[str(t)],
                      free=unbounded[t],paired_year=models['shared'][str(t)])
        row = dict(panel=name,target=t,stop=k,training=source,transfer28=int(key in flags['transfer28']),
                   shared46=int(key in flags['shared46']),boost=boost,weight=weight)
        for label,coef in fields.items():
            beta = np.r_[1.,coef]
            row[label+'_bias'] = v[1]@beta
            row[label+'_rmse'] = np.sqrt(beta@v@beta)
        # Sign convention is old reduced center minus legacy. Groups are additive.
        shift = v[1,1:]*(np.asarray(b['small'])-b['legacy'])
        row.update(level=shift[:4].sum(),location=shift[4:22].sum(),triple=shift[22:61].sum(),
                   pair=shift[61:72].sum(),residual=shift[72:84].sum(),bounded=shift[84:].sum())
        yield row


def sensitivity(stats):
    """Hold the entire evaluation year out, then omit one more window from training."""
    for source in rule.PANELS:
        target = {k:v for k,v in stats.items() if not k[0].startswith(source+'_')}
        test = fit.base.moments(target)
        for omit in ('none',*WINDOWS):
            train = {k:v for k,v in stats.items() if k[0].startswith(source+'_') and k[0][8:]!=omit}
            v = fit.base.moments(train)
            for name,ix,r in [('fold_buffered',fit.base.SMALL,.001),('paired_transfer',fit.TRANSFER,.0001)]:
                b = fit.base.previous.refit(v,ix,.3,r,np.ones(len(v)))
                def metrics(q):
                    return abs(q[:,1]@b).mean(),np.sqrt(b@q@b).mean()
                x,y = metrics(v)
                u,w = metrics(test)
                yield dict(training=source,omitted=omit,method=name,cells=len(v),
                           rank=int(np.linalg.matrix_rank(v[:,1,ix])),
                           train_bias=x,train_rmse=y,eval_bias=u,eval_rmse=w)


def save(stats):
    verify()
    write('ablation',list(audit(stats)))
    write('sensitivity',list(sensitivity(stats)))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    save(collect(args.workers))
