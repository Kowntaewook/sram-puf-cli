"""Reproduce historical boot-window exclusions and isolate calibration changes."""
import argparse

import numpy as np

import bridge48_fit as fit
import bridge48_report as report
from bridge48_study import rule, verify, write
from narrow48_audit import original_draws, refit


def controls(stats, short, w):
    # All rows of this fold exclude both years of w from every estimated coefficient.
    keys = [k for k in sorted(short) if k[0][8:]!=w]
    q = np.stack([short[k]/short[k][1,1] for k in keys])
    weight = np.array([1. if k[2]=='all' else 2. for k in keys])
    base = [i for i in range(1,62) if i!=13]
    def derive(ix):
        return refit(q,ix,.001,.0000004,weight)[1:]
    stable = rule.old.old.models()[w]
    narrow = rule.old.models()[w]
    np.testing.assert_allclose(fit.base.base.train(short,w),stable,rtol=1e-6,atol=1e-7)
    fit72 = {k:v[:73,:73] for k,v in stats.items()}
    np.testing.assert_allclose(fit.base.train(fit72,w),narrow,rtol=1e-6,atol=1e-7)
    raw = fit.train(stats,w,raw=True)
    return dict(stable=stable, loss45=derive(base), shape45=derive(base+list(range(62,73))),
                narrow=narrow, blend=(np.asarray(narrow)+rule.old.fallback())/2,
                penalty=fit.train(stats,w,raw=True,equal=False,residuals=False),
                equal=fit.train(stats,w,raw=True,residuals=False), residuals=raw,
                fallback=rule.fallback(), bridge=rule.adapt(raw,'new-window'))


def ablation(stats, short):
    focus = {(r['panel'],r['target'],r['stop']) for r in report.historical() if r['focus']}
    for w in fit.WINDOWS:
        models = controls(stats,short,w)
        for k in sorted(stats):
            panel,t,stop = k
            if panel[8:]!=w:
                continue
            q = stats[k]/stats[k][1,1]
            row = dict(panel=panel,target=t,stop=stop,focus=int(k in focus),
                       xmc2015=int(panel.startswith('XMC2015')))
            for name,v in models.items():
                b = np.r_[1., v, np.zeros(rule.SIZE-len(v))]
                row[name+'_bias'] = q[1]@b
                row[name+'_rmse'] = np.sqrt(b@q@b)
            yield row


def run(stats, short):
    for name,b in fit.solve(stats).items():
        np.testing.assert_allclose(b,rule.models()[name],rtol=1e-6,atol=1e-7)
    write('ablation',list(ablation(stats,short)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args = parser.parse_args()
    verify()
    stats = fit.collect(args.workers)
    run(stats,original_draws({k:v[:73,:73] for k,v in stats.items()}))
