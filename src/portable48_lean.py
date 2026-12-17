"""One final independent draw on XMC after the 30-board low-cost miss at 0.2 pp."""
import portable48_budget as budget


def select(total,target,calendar=False):
    name = budget.choose(total,target,calendar)
    if name=='prefix30' and target==.2:
        return 'prefix36'
    return name


def replay():
    import numpy as np
    import budget48_study as b
    import conditional48_study as old
    import portable48_fit as fit
    import portable48_confirm as check
    import portable48_rules as rules
    import portable48_study as study

    check.verify()
    p = 'XMC2016'
    frame = fit.source.pairs(p).mean(axis=1)
    truth = frame.mean()
    scores,prices = [],[]
    for sample,seed in [('fresh',20280311),('confirm',20280321)]:
        boards,cols = b.draw(p,seed,500000)
        stops = b.stopping(p,boards,cols)
        fn,req = b.fixed(p,boards,seed,46,7,truth)
        ref = fn('cf')
        for name,(n,m) in [('economy',(24,48)),('prefix30',rules.BITS['prefix30']),
                           ('prefix36',rules.BITS['prefix36'])]:
            y = fit.audit(b.rng(p,seed,1900+m),frame,boards[:,:n],m)
            triple,bad = fit.calc(y,m,len(frame))
            if bad.any():
                raise ValueError('Review degenerate trials.')
            extra = np.zeros_like(boards)
            extra[:,:n] = 511
            for target,ns in stops.items():
                if name!=select(len(frame),target):
                    continue
                for k in ('all','early',24,36,48):
                    mask = np.ones(len(ns),bool) if k=='all' else ns<48 if k=='early' else ns==k
                    if not mask.any():
                        continue
                    ids = np.flatnonzero(mask)[:5000]
                    base = b.baseline(p,cols[ids],ns[ids])
                    for method,trip,requested in [(name,triple-truth,extra),('fixed46',ref,req)]:
                        label = dict(sample=sample,panel=p,target=target,method=method,stop=k)
                        scores.append(dict(**label,**study.score_interval(trip,ref,mask),
                                           exceed_pct=float(100*(abs(trip[0,mask])>target).mean())))
                        prices.append(dict(**label,**b.charge(p,base,requested[ids])))
    fit.write('lean',scores+old.aggregate(scores))
    fit.write('lean_cost',prices+old.aggregate(prices,True))


if __name__=='__main__':
    replay()
