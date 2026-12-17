"""Rebuild the XMC fits with residual tail frequencies."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import bridge48_fit as base
import bridge48_study as reference
import scale48_method as rule
from moment48_fit import boot, budget, old, prev, rare, WINDOWS


@lru_cache(None)
def profile(panel, window):
    with np.load(boot.DATA/(panel.lower()+'.npz')) as data:
        index = data['windows'].tolist().index(window)
        pairs = data['counts'][:, index].astype(float)*100/boot.metadata(panel)['bits']
    return np.asarray([rule.profile(p) for p in pairs]).T.copy()


def columns(panel, window, ids, y, med, z, v, residual):
    q = profile(panel, window)
    return [*base.columns(panel, window, ids, y, med, z, v, residual),
            *(a[ids].mean(1) for a in q)]


def moments(panel, window, boards, cols, conditional=False):
    f, selected, variance, stops = prev.assignments(panel, window, boards, cols)
    if conditional:
        hit = np.flatnonzero(stops[.5] == 48)[:180000]
        if len(hit) != 180000:
            raise ValueError('Insufficient historical conditional assignments.')
        boards, selected = boards[hit], selected[hit]
        stops = {.5: stops[.5][hit]}
    result = {}
    for n in sorted({rule.PREFIX[t] for t in stops}):
        ids = boards[:, :n]
        y, v = f[ids], variance[ids]
        z = selected[:, :n]-y
        med = np.median(y, axis=1)
        r = (rule.prior.old.weight(y, med[:,None], v)*z).mean(1)
        args = columns(panel, window, ids, y, med, z, v, r)
        for t,k in stops.items():
            if n != rule.PREFIX[t]:
                continue
            rest = rule.old.old.old.old.terms(k, t, *args[:12])
            x = np.stack(np.broadcast_arrays(med-f.mean(), *rest, *args[12:]), axis=1)
            levels = (48,) if conditional else ((24,36,48) if window in old.WINDOWS else ('all',))
            for stop in levels:
                if not conditional and t == .5 and stop == 48:
                    continue
                obs = x if stop == 'all' else x[k == stop]
                result[panel+'_'+window,t,stop] = obs.T@obs
    return result


def historical(job):
    panel, j = job
    seed = prev.SEEDS['fresh']*100+j
    if panel == 'XMC2015':
        ids, cols, _ = old.study.fit.draw15(seed, 200000)
    else:
        ids, cols = budget.draw(panel, seed, 200000)
    return [moments(panel,w,ids,cols) for w in (prev.EXTRA if j == 6 else old.WINDOWS)]


def conditional(exe, panel):
    seed = prev.TAIL['fresh']*10+old.PANELS.index(panel)
    data = subprocess.run([exe, str(seed), '180032'], input=rare.payload(panel),
                          stdout=subprocess.PIPE, check=True)
    rows = np.frombuffer(data.stdout, dtype=rare.RECORD)
    lookup = np.full(512,-1,dtype=int)
    lookup[budget.TRIPLE_MASK] = np.arange(84)
    result = []
    for j,w in enumerate(old.WINDOWS):
        part = rows[rows['window']==j]
        masks = budget.BITS[part['perm'][:,boot.BLOCK]].sum(2)
        result.append(moments(panel,w,part['ids'],np.tile(lookup[masks],(1,4)),True))
    return result


def collect(workers):
    reference.verify()
    stats = {}
    with ProcessPoolExecutor(max_workers=workers) as pool, TemporaryDirectory() as tmp:
        exe = rare.build(tmp)
        jobs = [pool.submit(conditional,exe,p) for p in old.PANELS]
        jobs += [pool.submit(historical,(p,j)) for j in range(7) for p in old.PANELS]
        for job in jobs:
            for block in job.result():
                for key, gram in block.items():
                    stats[key] = stats.get(key,0.)+gram
    return stats


def full(stats, use_tails=True, mse=.0005, ridge=.0000001):
    cells = np.stack([stats[k]/stats[k][1,1] for k in sorted(stats)])
    q = cells.mean(0)
    a = cells[:,1]
    h = a.T@a/len(a)+mse*q+ridge*np.diag(q.diagonal())
    last = rule.SIZE if use_tails else rule.old.SIZE
    idx = np.array([i for i in range(1,last+1) if i!=13])
    b = np.zeros(rule.SIZE)
    b[idx-1] = np.linalg.solve(h[np.ix_(idx,idx)], -h[idx,0])
    return b.round(10).tolist()


def solve(stats):
    # Keep the original 77-term fit for window omissions. Never remix a mixed predictor.
    limit = rule.old.SIZE+1
    short = {k:v[:limit,:limit] for k,v in stats.items()}
    return {'joint':full(stats), **{p:rule.fallback() for p in old.PANELS},
            **{w:rule.mix(base.train(short,w,raw=True)) for w in WINDOWS}}


def save(stats):
    rule.MODEL.write_text(json.dumps(solve(stats), indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--check', action='store_true', help='Compare a refit to the frozen vectors.')
    args = parser.parse_args()
    stats = collect(args.workers)
    if args.check:
        for name, b in solve(stats).items():
            np.testing.assert_allclose(b, rule.models()[name], rtol=1e-6, atol=1e-7)
    else:
        save(stats)
