"""Empirical audit intervals for consecutive starts and unordered UNO records."""
from math import sqrt
from random import Random
from statistics import fmean, median, stdev

import transfer48_followup as old

base = old.main.prev
OUT = base.base.taltech.OUT/'balance48'


def anchor(n, target, stop, med):
    """Scalar or array. Rates and targets are in percentage points."""
    start = stop == 24
    location = med + .09 - .10*(med-3.6) - .07*(target-.35) + .015*start
    variance = .069**2*24/n + .0035*(med-3.6) + .0006*start
    return location, (variance+abs(variance))/2


def balanced(n, target, stop, med, full, sampled, noise):
    location, variance = anchor(n, target, stop, med)
    # Retain the centered fluctuation from the original randomized audit.
    return location + (sampled-full), base.base.Z*(variance+noise)**.5


def interval(rows, total, target, stop):
    n = base.prefix(total, target)
    if stop not in (24, 36, 48) or not isinstance(rows, list) or len(rows) != n:
        raise ValueError(f'Provide the actual stopping count and {n} audit slots.')
    means, counts = [], []
    for row in rows:
        if not isinstance(row, dict) or set(row) != {'mean_pct', 'mismatches'}:
            raise ValueError('Each slot needs mean_pct and mismatches.')
        y, x = row['mean_pct'], row['mismatches']
        if (not base.rate(y) or y > 100*20/36+1e-12 or type(x) != int
                or not 0 <= x <= old.SHORT_BITS or (y == 0 and x)):
            raise ValueError('Check the 36-pair mean and the count out of 160.')
        means.append(y)
        counts.append(x)
    noise = fmean(y*(100-y) for y in means)/(n*old.SHORT_BITS)
    c, w = balanced(n, target, stop, median(means), fmean(means),
                    100*fmean(counts)/old.SHORT_BITS, noise)
    if w <= 0:
        raise ValueError('Zero estimated uncertainty.')
    return base.base.summarize(c, c-w, c+w)


def complete_plan(seed):
    return [dict(slot=i, positions=list(range(1, 10)))
            for i in Random(seed).sample(range(1, 11), 5)]


def complete(rows):
    """Five uniform boards from ten. Each row holds all 36 pair percentages."""
    if not isinstance(rows, list) or len(rows) != 5:
        raise ValueError('Supply five complete boards in the scheduled order.')
    regular, flagged = [], []
    for row in rows:
        if not isinstance(row, list) or len(row) != 36 or not all(map(base.rate, row)):
            raise ValueError('Provide 36 percentages per board.')
        (flagged if max(row) > old.THRESHOLD else regular).append(fmean(row))
    if len(flagged) > 1:
        raise ValueError('The rule supports at most one exceptional board.')
    n = len(regular)
    m = fmean(regular)
    u = (n+5)/10*stdev(regular)*sqrt(1/n-1/(n+5))
    scale = sqrt(.6*u*u + .4*(.03*m)**2)
    if scale <= 0:
        raise ValueError('Zero estimated uncertainty.')
    if flagged:
        c, w = .9*m + .1*flagged[0], 2.33*scale
    else:
        # Allow for the unobserved contribution of one exceptional board.
        c, w = m + .375, 1.85*scale + .375
    return base.base.summarize(c, c-w, c+w)
