"""Rebuild XMC calibration and the two sensitivity analyses from historical draws."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import moment48_method as rule
import tail48_report as report
import tail48_study as prev

old, rare, budget, boot = prev.old, prev.rare, prev.budget, prev.boot
WINDOWS = (*old.WINDOWS, *prev.EXTRA)


@lru_cache(None)
def profile(panel, window):
    f, triples, _ = prev.previous.table(panel, window)
    return np.asarray([rule.profile(y, scores) for y,scores in zip(f,triples)]).T.copy()


def components(y, med, z, v, residual):
    d = y-med[:,None]
    sd = np.sqrt(v)
    g = np.clip(2-2*v.sum(1)/(1+(d*d).sum(1)), -.7, 1.)
    return (d.mean(1), y.std(1), g, np.abs(d).mean(1), residual,
            z.mean(1), (z*d).mean(1), (z*z-v).mean(1), np.median(sd, axis=1),
            (d*sd).mean(1), (d/(1+v)).mean(1), (z/(1+v)).mean(1))


def columns(panel, window, ids, y, med, z, v, residual):
    q = profile(panel, window)
    d = y-med[:,None]
    return [*components(y, med, z, v, residual),
            *(a[ids].mean(1) for a in q),
            *((d*a[ids]).mean(1) for a in q[:5]),
            *((z*a[ids]).mean(1) for a in q[:5])]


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
            rest = rule.terms(k, t, *args[:12])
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
    prev.verify()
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

def solve(stats, lam=.017, ridge=.0005, scale=.035):
    """One coefficient vector, plus refits after removing entire years or windows."""
    previous = report.cells(report.read('xmc'))
    def train(omit='joint'):
        risk, bias = [], []
        for key in sorted(stats):
            panel, t, stop = key
            if panel[:7] == omit or panel[8:] == omit:
                continue
            gram = stats[key]/stats[key][1,1]
            weight = 1.
            if stop != 'all':
                old_bias = abs(previous[key]['adjusted']['bias_pp'])
                weight = max(1., scale/max(.0004,old_bias))**2
            risk.append(gram)
            bias.append(weight*np.outer(gram[1],gram[1]))
        q = np.mean(risk,axis=0)
        h = np.mean(bias,axis=0)+lam*(q+ridge*np.diag(q.diagonal()))
        return np.linalg.solve(h[1:,1:],-h[1:,0]).round(10).tolist()
    return {s:train(s) for s in ('joint',*old.PANELS,*WINDOWS)}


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
