"""Anonymous external regression using only reached scores and the initial reservation."""

from math import sqrt
from statistics import fmean

import center48
import variance48_external as baseline
from strata48_method import PREFIX, summarize

CHOICES = ('partial', 'mix')
CHANGES = ('original', 'thin_low', 'thin_high', 'random20', 'low20', 'middle20', 'upper20')
COEFFICIENTS = (
    3.249288,
    0.102685,
    0.365226,
    1.622128,
    0.298196,
    -0.353395,
    0.186667,
    0.11426,
    -1.416226,
    -5.200069,
    3.941725,
    0.474094,
    2.498538,
    2.444766,
    2.04433,
    -0.301955,
)


def deficit(t, k):
    return max(0.0, 2.95 - t * sqrt(k)) if k < 48 else 0.0


def features(mean, low, high, under3, after, t, k):
    """Scalar and array versions share the same terms. No population size or proportions."""
    d = deficit(t, k)
    final = max(0.0, 6 * t - 2.25) if k == 48 else 0.0

    def positive(x):
        return (x + abs(x)) * 0.5

    return (
        1.0,
        mean,
        low,
        high,
        under3,
        d * min(1.0, k / PREFIX[t]),
        final,
        low * d,
        low * final,
        low**2,
        positive(0.20 - low),
        positive(0.10 - low),
        positive(low - 0.25),
        low**2 * d,
        low**2 * final,
        after - low,
    )


def estimate(terms):
    return sum(a * b for a, b in zip(COEFFICIENTS, terms, strict=True))


def radius(total, t, k):
    return 2.70 * sqrt(1 / PREFIX[t] - 1 / total) + 0.055 * min(1.0, deficit(t, k)) + 0.27


def calculate(data, total, target, stop, method):
    if method == 'partial':
        return baseline.calculate(data, total, target, stop, method)
    if method != 'mix':
        raise ValueError('Choose partial or mix before sampling.')
    out = center48.calculate(data, total, target, stop)
    y = [fmean(r['pairs_pct']) for r in data['prefix']]
    obs = y + data['continuation_pct']
    low = fmean(v < 1 for v in obs)
    # When k < n, these chips still belong to the paid, preassigned prefix.
    after = fmean(v < 1 for v in y[stop:]) if stop < len(y) else low
    terms = features(
        fmean(obs), low, fmean(v >= 9 for v in y), fmean(v < 3 for v in obs), after, target, stop
    )
    point = min(max(obs), max(min(obs), estimate(terms)))
    h = radius(total, target, stop)
    out.update(
        summarize(point, point - h, point + h),
        method=method,
        conditional_center_pct=point,
        interval_shift_pp=0.0,
        calibration='fitted_on_three_compositions',
        requires_manufacturer=False,
    )
    return out
