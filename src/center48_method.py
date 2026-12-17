"""Bounded center adjustment for an existing randomized consecutive-start audit."""
from math import sqrt
from random import Random
from statistics import fmean, median, pvariance

import balance48_method as old
import boot

OUT = old.base.base.taltech.OUT/'center48'
BITS = old.old.SHORT_BITS


def weight(score, med, triple_var):
    """Smooth in the score difference until clipping. Units are percentage points."""
    # Absolute-value forms of max(x,.3) then min(x,3), for scalars and arrays.
    x = (score-med)**2/(1+triple_var)
    x = (x+.3+abs(x-.3))/2
    return (x+3-abs(x-3))/2


def correction(anchor, full, fluctuation, half, residual):
    """Return displacement from the median-based anchor, preserving the old tails."""
    cap = .75*half
    move = (2/3)*(full-anchor-.7*residual)
    bounded = (abs(move+cap)-abs(move-cap))/2
    return fluctuation + (abs(fluctuation) <= cap)*(bounded-fluctuation)


def schedule(total, target, seed):
    n = old.base.prefix(total, target)
    _, columns = boot.draw(Random(f'triple-{seed}'), total)
    return [dict(slot=i+1, triple=[j+1 for j in boot.TRIPLES[col]], records=9, draws=BITS)
            for i, col in enumerate(columns[:n])]


def interval(rows, total, target, stop):
    n = old.base.prefix(total, target)
    if stop not in (24, 36, 48) or not isinstance(rows, list) or len(rows) != n:
        raise ValueError(f'Supply the actual stopping count and {n} reserved slots.')
    means, counts, triples, variances = [], [], [], []
    for row in rows:
        if not isinstance(row, dict) or set(row) != {'pairs_pct', 'triple', 'mismatches'}:
            raise ValueError('Each slot needs pairs_pct, triple and mismatches.')
        pairs, positions, x = row['pairs_pct'], row['triple'], row['mismatches']
        if not isinstance(pairs, list) or len(pairs) != 36 or not all(map(old.base.rate, pairs)):
            raise ValueError('Provide 36 full pair percentages per board in lexicographic order.')
        if (not isinstance(positions, list) or len(positions) != 3 or
                not all(type(i) == int and 1 <= i <= 9 for i in positions) or len(set(positions)) != 3):
            raise ValueError('Provide the original three distinct assigned positions from 1 to 9.')
        y = fmean(pairs)
        if (y > 100*20/36+1e-12 or type(x) != int or not 0 <= x <= BITS or (not y and x)):
            raise ValueError('Check the 36-pair mean and mismatch count out of 160.')
        values = [(pairs[a]+pairs[b]+pairs[c])/3 for a,b,c in boot.TRIPLE_PAIRS]
        col = boot.INDEX[tuple(sorted(i-1 for i in positions))]
        means.append(y)
        triples.append(values[col])
        variances.append(pvariance(values))
        counts.append(x)
    med, full = median(means), fmean(means)
    noise = fmean(y*(100-y) for y in means)/(n*BITS)
    anchor, var = old.anchor(n, target, stop, med)
    half = old.base.base.Z*sqrt(noise+var)
    if half <= 0:
        raise ValueError('Zero estimated uncertainty.')
    residual = fmean(weight(y, med, v)*(triple-y)
                     for y, v, triple in zip(means, variances, triples))
    fluctuation = 100*fmean(counts)/BITS-full
    center = anchor+correction(anchor, full, fluctuation, half, residual)
    return old.base.base.summarize(center, center-half, center+half)
