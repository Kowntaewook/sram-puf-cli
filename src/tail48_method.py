"""Stop-aware XMC audit center. All inputs come from the existing reservation."""
from math import sqrt
from statistics import fmean, median, pvariance

import center48 as previous
import center48_method as old

OUT = old.OUT.parent/'tail48'
BITS = old.BITS
PREFIX = old.old.base.PREFIX


def clip(x, low, high):
    return x.clip(low, high) if hasattr(x, 'clip') else max(low, min(x, high))


def adjustments(target, stop, med, full, anchor, half, fluctuation, residual,
                sum_squares, sum_variance):
    """Return two disjoint changes to the old shift, for scalar and batch replay."""
    cap = .75*half
    inner = abs(fluctuation) <= cap
    g = clip(2-2*sum_variance/(1+sum_squares), -.7, 1.)
    signal = full-anchor-.7*residual
    first = {.2:.024, .3:.018, .4:.019, .5:.009}[target]*g
    second = {.2:-.009, .3:0., .4:-.045*g, .5:-.055*g}[target]
    last = {.2:0., .3:-.019, .4:-.019, .5:(1/3-.7)*signal}[target]
    move = .7*signal + (stop == 24)*first + (stop == 36)*second + (stop == 48)*last
    center_change = clip(move, -cap, cap) - clip((2/3)*signal, -cap, cap)
    tail_change = -.09*(med-3.6)
    return inner*center_change, (abs(fluctuation) > cap)*tail_change


def calculate(data, total, target, stop):
    """Reuse all input, design and stopping checks, then change only the center."""
    result = previous.calculate(data, total, target, stop)
    rows = data['prefix']
    n = len(rows)
    values = [fmean(r['pairs_pct']) for r in rows]
    med, full = median(values), fmean(values)
    variance, residual = [], []
    for row, y in zip(rows, values):
        pairs = row['pairs_pct']
        scores = [(pairs[a]+pairs[b]+pairs[c])/3 for a,b,c in old.boot.TRIPLE_PAIRS]
        col = old.boot.INDEX[tuple(sorted(i-1 for i in row['triple']))]
        v = pvariance(scores)
        variance.append(v)
        residual.append(old.weight(y, med, v)*(scores[col]-y))
    anchor, var = old.old.anchor(n, target, stop, med)
    noise = fmean(y*(100-y) for y in values)/(n*BITS)
    half = old.old.base.base.Z*sqrt(noise+var)
    fluctuation = 100*fmean(r['mismatches'] for r in rows)/BITS-full
    core, tail = adjustments(target, stop, med, full, anchor, half, fluctuation, fmean(residual),
                             sum((y-med)**2 for y in values), sum(variance))
    center = result['verification_pct']+core+tail
    result.update(old.old.base.base.summarize(center, center-half, center+half),
                  method='adjusted', core_delta_pp=core, tail_delta_pp=tail)
    return result
