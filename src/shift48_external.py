"""Anonymous external regression using only reached scores and the initial reservation."""

from math import sqrt
from statistics import fmean

import center48
import variance48_external as baseline
from strata48_method import PREFIX, summarize

CHOICES = ('partial', 'mix', 'tilt', 'mix_free', 'tilt_free')
CHANGES = ('original', 'thin_low', 'thin_high', 'random20', 'low20', 'middle20', 'upper20')
FOLLOW = (*CHANGES, 'mixed20')
TILT = (
    2.975851,
    0.067276,
    -0.482395,
    1.946678,
    0.018202,
    -0.244424,
    0.167919,
    2.659095,
    -1.253912,
    -1.583223,
    3.817239,
    1.021008,
    1.506051,
    -0.585792,
    1.542274,
    -0.162399,
    0.965204,
    0.330547,
    0.083939,
    0.433799,
    -0.915262,
    -0.208138,
    -0.036678,
)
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


def extended(terms, upper, t, k):
    d = deficit(t, k)
    low, under3, extra = terms[2], terms[4], terms[-1]
    return (
        *terms,
        upper * max(0.0, 1 - 0.45 * d),
        max(0.0, 1 - d),
        d * d,
        d * under3,
        d * d * low,
        d * d * under3,
        extra * d,
    )


def estimate(terms, coefficients=COEFFICIENTS):
    return sum(a * b for a, b in zip(coefficients, terms, strict=True))


def radius(total, t, k):
    return 2.70 * sqrt(1 / PREFIX[t] - 1 / total) + 0.055 * min(1.0, deficit(t, k)) + 0.27


def calculate(data, total, target, stop, method):
    if method == 'partial':
        return baseline.calculate(data, total, target, stop, method)
    if method not in CHOICES:
        raise ValueError('Select the external method before sampling.')
    out = center48.calculate(data, total, target, stop)
    y = [fmean(r['pairs_pct']) for r in data['prefix']]
    obs = y + data['continuation_pct']
    low = fmean(v < 1 for v in obs)
    # When k < n, these chips still belong to the paid, preassigned prefix.
    after = fmean(v < 1 for v in y[stop:]) if stop < len(y) else low
    terms = features(
        fmean(obs), low, fmean(v >= 9 for v in y), fmean(v < 3 for v in obs), after, target, stop
    )
    coefficients = COEFFICIENTS
    if method in ('tilt', 'tilt_free'):
        terms = extended(terms, fmean(6 <= v < 9 for v in obs), target, stop)
        coefficients = TILT
    raw = estimate(terms, coefficients)
    point = min(100.0, max(0.0, raw)) if method.endswith('_free') else min(max(obs), max(min(obs), raw))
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
