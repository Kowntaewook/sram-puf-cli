"""Replays for the post-transfer protocol revision. See PORTABLE48_FOLLOWUP.md."""
from concurrent.futures import ProcessPoolExecutor
import sys
from tempfile import TemporaryDirectory

import numpy as np

import boot
import budget48_study as b
import conditional48_study as old
import portable48_fit as fit
import portable48_rules as rules
import portable48_study as study
import taltech

TESTS = dict(fresh=20280111,confirm=20280121)


def verify():
    study.verify()
    taltech.check_hash(boot.ROOT/'src/portable48_rules.py',
                       '785f2f27b824d69c5b426b59f27f60efd4c82c34945be385bcc6325e4aaa9586')
    taltech.check_hash(boot.ROOT/'validation/PORTABLE48_FOLLOWUP.md',
                       '40dbb981e809a9a644df9a470276ffef337f6a3948b1113853acd3101e19ef92')


def extend(panel,frame,seed,boards,bank,requests):
    for name in ('margin','narrow','full24'):
        del bank[name],requests[name]
    if len(frame)>96:
        for name,(n,bits) in rules.BITS.items():
            y = fit.audit(b.rng(panel,seed,1200+bits),frame,boards[:,:n],bits)
            trip,_ = fit.calc(y,bits,len(frame))
            bank[name] = trip-frame.mean()
            extra = np.zeros_like(boards)
            extra[:,:n] = 511
            requests[name] = extra
    else:
        for name,k in rules.SUBSETS.items():
            fn,requests[name] = b.fixed(panel,boards,seed,24,k,frame.mean())
            bank[name] = fn('t')


def one(job):
    p,sample,records = job
    seed = TESTS[sample]
    if records is None:
        boards,cols = b.draw(p,seed,study.COUNT)
        ns = b.stopping(p,boards,cols)
    else:
        seed += 30
        boards,cols = fit.source.rare.complete(records,seed)
        ns = {.2:records[:,1]}
    return study.compare(p,sample,boards,cols,ns,seed,extend)


def run(workers,rare):
    verify()
    if rare:
        jobs = []
        with TemporaryDirectory() as tmp:
            exe = fit.source.rare.build(tmp)
            for sample,seed in TESTS.items():
                records = np.concatenate(fit.source.paths(exe,seed*100,study.ATTEMPTS,workers))
                jobs.append(('STM32',sample,records))
    else:
        jobs = [(p,s,None) for p in b.PANELS for s in TESTS]
    with ProcessPoolExecutor(max_workers=min(len(jobs),workers)) as pool:
        parts = list(pool.map(one,jobs))
    for index,view in enumerate(('coverage','cost')):
        rows = [r for batch in parts for r in batch[index] if not rare or r['stop']!='all']
        if not index and any(r['invalid'] for r in rows):
            raise ValueError('Review degenerate trials before pooling.')
        pooled = old.aggregate(rows,bool(index))
        fit.write(('replay_' if rare else 'followup_')+view,
                  [r for r in rows if r['stop'] in ('all','early')]+pooled)


def report():
    def index(name,stop):
        return {(r['panel'],r['target'],r['method']):r for r in fit.read(name)
                if r['sample']=='pooled' and r['stop']==stop}
    regular = index('followup_coverage','all')
    early = index('followup_coverage','early')
    early.update(index('replay_coverage','early'))
    price = index('followup_cost','all')
    rows = []
    for p in b.PANELS:
        total = len(fit.source.pairs(p))
        route = rules.route(total,p=='STM32')
        for t in fit.TARGETS:
            candidates = [k for k in regular if k[:2]==(p,t) and regular[k]['near'] and early[k]['near']]
            cheapest = min(candidates,key=lambda k:(price[k]['added'],regular[k]['width_pp'])) if candidates else None
            for key in [(p,t,route),(p,t,'fixed46'),(p,t,'fixed40'),(p,t,'pairs8'),
                        (p,t,'economy'),(p,t,'reuse')]:
                a,e,c = regular[key],early[key],price[key]
                rows.append(dict(panel=p,total=total,target=t,method=key[2],primary=int(route==key[2]),
                                 all_pct=a['coverage_pct'],early_pct=e['coverage_pct'],
                                 all_pass=a['near'],early_pass=e['near'],early_trials=e['trials'],
                                 width_pp=a['width_pp'],early_width_pp=e['width_pp'],
                                 audit_rmse_pp=a['rmse_pp'],unit=c['unit'],added=c['added'],
                                 peak=c['peak'],lowest_passing=cheapest[2] if cheapest else None,
                                 lowest_added=price[cheapest]['added'] if cheapest else None))
    fit.write('summary',rows)


if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 3,False)
    run(int(sys.argv[1]) if len(sys.argv)>1 else 3,True)
    report()
