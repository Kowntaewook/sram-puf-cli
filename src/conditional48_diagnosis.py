"""Replay the previous failure cells and attribute missed mass before the new check."""
import numpy as np

import budget48_check as check
import budget48_report as report
import budget48_study as b
import conditional48_fit as fit
import conditional48_method as rule


def reserve_detail(panel,seed,count):
    boards,_ = b.draw(panel,seed,count)
    v = fit.pairs(panel)
    rng = b.rng(panel,seed,210)
    labels = rng.integers(len(v),size=(count,12))
    tail = rng.permuted(np.broadcast_to(np.arange(36,48),labels.shape),axis=1)
    slots = b.slots(labels,tail)[:,:8]
    cols = rng.integers(36,size=labels.shape)[:,:8]
    ids = boards[np.arange(count)[:,None],slots]
    x = v[ids,cols]
    triple,_ = b.reserve(panel,boards,seed,8,v.mean())
    if not np.allclose(x.mean(1)-v.mean(),triple[0],atol=1e-12,rtol=0):
        raise ValueError('8쌍 배정 불일치')
    return triple,(v.mean(1)[ids]>5).any(1),(x>8).any(1),x.std(axis=1,ddof=1)


def pair_diagnosis():
    p = 'XMC2016'
    ref, = [r for r in b.read('transfer') if r['sample']=='pooled' and r['panel']==p and
            r['target']==.4 and r['stop']=='all' and r['method']=='reserve_8']
    parts = [reserve_detail(p,*spec) for spec in b.TEST.values()]
    trip,top,large,sd = (np.concatenate(items,axis=-1) for items in zip(*parts))
    if report.score(trip,slice(None))['hits']!=ref['hits']:
        raise ValueError('8쌍 포함 건수 불일치')
    total = ref['trials']-ref['hits']
    rows = []
    for name,mask in [('all',np.ones(len(sd),bool)),('board_gt5',top),('pair_gt8',large),
                      ('no_board_gt5',~top),('no_pair_gt8',~large),
                      ('neither',~large&~top),('board_only',~large&top),
                      ('pair_only',large&~top),('both',large&top)]:
        if not mask.any():
            continue
        r = report.score(trip,mask)
        misses = r['trials']-r['hits']
        rows.append(dict(event=name,**r,misses=misses,miss_share_pct=100*misses/total,
                         sd_pp=float(sd[mask].mean()),event_pct=float(100*mask.mean())))
    fit.write('tail',rows)


def failures(panel):
    v = fit.pairs(panel).mean(1)
    truth = v.mean()
    chunks = []
    for seed in check.TEST.values():
        boards,cols = b.draw(panel,seed,300000)
        ns = b.stopping(panel,boards,cols)
        estimate,_ = b.fixed(panel,boards,seed,46,7,truth)
        full = v[boards[:,:46]]-truth
        chunks.append((estimate('cf'),ns,{n:full[:,:n].mean(1) for n in (24,36)},
                       {n:full[:,n:].mean(1) for n in (24,36)}))
    trip = np.concatenate([part[0] for part in chunks],axis=1)
    rows = []
    for p,t in rule.FOCUS:
        if p!=panel:
            continue
        stop = np.concatenate([part[1][t] for part in chunks])
        front,back = [np.where(stop==24,*[np.concatenate([part[j][n] for part in chunks])
                                         for n in (24,36)]) for j in (2,3)]
        control = b.rng(panel,20270804,round(10*t)).permutation(stop)
        for group in ('early',24,36):
            mask = stop<48 if group=='early' else stop==group
            if not mask.any():
                continue
            r = report.score(trip,mask)
            ref, = [a for a in b.read('sensitivity') if a['sample']=='pooled' and a['panel']==p
                    and a['target']==t and a['stop']==group]
            if (r['hits'],r['trials'])!=(ref['hits'],ref['trials']):
                raise ValueError('기존 46×7 결과와 다릅니다.')
            perm = report.score(trip,control<48 if group=='early' else control==group)
            part = (front*stop/46)[mask].mean()
            tail = (back*(46-stop)/46)[mask].mean()
            rows.append(dict(panel=p,target=t,stop=group,**r,front_pp=float(part),
                             rest_pp=float(tail),position_pp=float(r['bias_pp']-part-tail),
                             shuffled_pct=perm['coverage_pct']))
    return rows


if __name__=='__main__':
    report.verify()
    pair_diagnosis()
    fit.write('causes',[r for p in ('XMC2016','STM32') for r in failures(p)])
