"""Rebuild stable48 from the original development draws and audit historical influences."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import moment48_fit as base
import moment48_study as reference
import stable48_method as rule
from moment48_fit import boot, budget, old, prev, rare, WINDOWS


@lru_cache(None)
def profile(panel, window):
    _, triples, _ = prev.previous.table(panel, window)
    with np.load(boot.DATA/(panel.lower()+'.npz')) as data:
        index = data['windows'].tolist().index(window)
        pairs = data['counts'][:, index].astype(float)*100/boot.metadata(panel)['bits']
    return np.asarray([rule.profile(p,t) for p,t in zip(pairs,triples,strict=True)]).T.copy()


def columns(panel, window, ids, y, med, z, v, residual):
    q = profile(panel, window)
    d = y-med[:,None]
    return [*base.columns(panel, window, ids, y, med, z, v, residual),
            *(a[ids].mean(1) for a in q[:6]),
            *((d*a[ids]).mean(1) for a in q[6:])]


def moments(panel, window, boards, cols, conditional=False):
    f, selected, variance, stops = prev.assignments(panel, window, boards, cols)
    if conditional:
        hit = np.flatnonzero(stops[.5] == 48)[:45000]
        if len(hit) != 45000:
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
            rest = rule.old.terms(k, t, *args[:12])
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
    data = subprocess.run([exe, str(seed), '45032'], input=rare.payload(panel),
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


def train(stats, omit='joint', guarded=True):
    keys = [k for k in sorted(stats) if omit not in (k[0][:7], k[0][8:])]
    if guarded and len({k[0][:7] for k in keys}) < 2:
        return rule.fallback()
    moments = np.stack([stats[k]/stats[k][1,1] for k in keys])
    w = np.array([1. if k[2] == 'all' else 2. for k in keys])
    w /= w.mean()
    q = moments.mean(0)
    a = moments[:,1]
    h = (a.T*w)@a/len(w) + .0065*q + .00002*np.diag(q.diagonal())
    # Constrain the median of the board-level triple SDs (position 13).
    idx = [i for i in range(1,rule.SIZE+1) if i != 13]
    b = np.zeros(rule.SIZE)
    b[np.array(idx)-1] = np.linalg.solve(h[np.ix_(idx,idx)], -h[idx,0])
    return b.round(10).tolist()


def solve(stats):
    return {s: train(stats,s) for s in ('joint',*old.PANELS,*WINDOWS)}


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
