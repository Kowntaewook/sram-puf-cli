"""Estimates from the reserved pair means and reached triple scores alone."""

from math import sqrt
from statistics import fmean, pstdev, stdev

import center48
from strata48_external import permutation_change
from strata48_method import PREFIX, summarize

# Frozen anonymous score frequencies from the first historical window.
FREQUENCIES = (80 / 345, 91 / 345, 9 / 345)
CHOICES = ('shape', 'bands', 'partial')


def estimates(mean, delta, sd, skew, low, middle, high, quiet, total, t, k):
    """Scalar or vector. These inputs never include a manufacturer, chip ID or frame mean."""
    n = PREFIX[t]
    unit = sqrt(1 / n - 1 / total)
    deficit = max(0.0, 2.95 - t * sqrt(k)) if k < 48 else 0.0
    final = max(0.0, 6 * t - 2.25) if k == 48 else 0.0
    # Sample moments only. An exploratory alternative without historical band counts.
    shape = mean + delta - sd + 0.45 * skew + 5.5 * quiet + 1.414
    yield 'shape', shape, 0.06 * deficit, 2.75 * unit + 0.60 * deficit + 0.30 * final
    # Two cumulative lower-tail controls and one upper-tail control.
    a, b, c = FREQUENCIES
    bands = mean + 0.15 * delta + 2.4 * (low - a) + 3.45 * (low + middle - a - b) - 5.5 * (high - c)
    shift = min(0.36, 0.30 * deficit) * min(1, k / n) - 0.10 * final
    half = 2.70 * unit + 0.055 * min(1, deficit)
    yield 'bands', bands, shift, half
    # Exploratory follow-up. Remove the control for the lowest band after the mixture stress.
    partial = mean + 0.15 * delta + 3.45 * (low + middle - a - b) - 5.5 * (high - c)
    yield 'partial', partial, 0.25 * shift, half + 0.27


def calculate(data, total, target, stop, method):
    if method not in CHOICES:
        raise ValueError('Select shape, bands or partial before sampling.')
    out = center48.calculate(data, total, target, stop)
    rows = data['prefix']
    y = [fmean(r['pairs_pct']) for r in rows]

    def score(r):
        boot = center48.rule.boot
        col = boot.INDEX[tuple(sorted(i - 1 for i in r['triple']))]
        return sum(r['pairs_pct'][j] for j in boot.TRIPLE_PAIRS[col]) / 3

    z = [score(r) for r in rows] + data['continuation_pct']
    delta = permutation_change(z, target, stop)
    obs = y + data['continuation_pct']
    mu = fmean(obs)
    s = pstdev(obs)
    skew = fmean(((v - mu) / s) ** 3 for v in obs) if s > 1.0e-12 else 0.0
    options = estimates(
        fmean(y),
        delta,
        stdev(obs),
        max(-1.0, min(1.5, skew)),
        fmean(v < 1 for v in y),
        fmean(1 <= v < 3 for v in y),
        fmean(v >= 9 for v in y),
        fmean(v < 0.1 for v in obs),
        total,
        target,
        stop,
    )
    (result,) = [r for r in options if r[0] == method]
    _, point, offset, half = result
    mid = point + offset
    out.update(
        summarize(point, mid - half, mid + half),
        method=method,
        conditional_center_pct=mid,
        interval_shift_pp=offset,
        permutation_change_pp=delta,
        calibration='historical_score_frequencies' if method != 'shape' else 'sample_moments',
        requires_manufacturer=False,
    )
    return out
