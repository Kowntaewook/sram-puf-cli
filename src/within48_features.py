"""Measured triple summaries. Never access the unmeasured pairs of a short row."""

import numpy as np
from numba import njit

import flex48
from within48 import EXTRA as FIELDS

INDEX = np.asarray(flex48.INDEX)


@njit(cache=True)
def observed(extra, scores, labels, sizes, full_pairs, triples, deviations, scale, n):
    for i in range(len(scores)):
        mean = scores[i].mean()
        sd = np.sqrt(((scores[i] - mean) ** 2).sum() / 47.0)
        if sd == 0 or scale[i] == 0:
            continue
        counts = np.zeros(len(sizes))
        totals = np.zeros(len(sizes))
        seen = np.zeros(len(sizes))
        pilot = np.zeros(len(sizes))
        fullmax = fullnext = 0.0
        ftop = -50.0
        for j in range(48):
            g = labels[i, j]
            seen[g] += 1
            if j < 3:
                pilot[g] += 1
            if j < n:
                counts[g] += 1
                totals[g] += scores[i, j]
                dev = deviations[i, j]
                fullnext = max(fullnext, min(fullmax, dev))
                fullmax = max(fullmax, dev)
                ftop = max(ftop, (scores[i, j] - mean) / sd)
        matched = 0.0
        big = small = 0.0
        first = second = 0.0
        noisy = 0.0
        top = -50.0
        short = power = 0.0
        for j in range(n, 48):
            g = labels[i, j]
            short += scores[i, j] - mean
            z = (scores[i, j] - mean) / sd
            top = max(top, z)
            dev = deviations[i, j]
            if dev > first:
                noisy = z
            second = max(second, min(first, dev))
            first = max(first, dev)
            power += dev * dev
            if counts[g] > 0:
                ids = INDEX[triples[i, j - n]]
                v = 0.0
                for k in range(n):
                    if labels[i, k] == g:
                        for l in ids:
                            v += full_pairs[i, k, l]
                dif = (v / 3 - totals[g]) / counts[g]
                matched += dif * ((sizes[g] - pilot[g]) / (seen[g] - pilot[g]))
                big = max(big, dif)
                small = min(small, dif)
        extra[i, 0] = matched / (sizes.sum() * scale[i])
        extra[i, 1] = big / sd
        extra[i, 2] = small / sd
        extra[i, 3] = first / sd
        extra[i, 4] = second / sd
        extra[i, 5] = fullmax / sd
        extra[i, 6] = fullnext / sd
        extra[i, 7] = noisy
        extra[i, 8] = top
        extra[i, 9] = ftop
        extra[i, 10] = short / (sd * (48 - n))
        extra[i, 11] = np.sqrt(power) / (sd * np.sqrt(48 - n))
        extra[i, 12] = scale[i] / sd


def build(f, obs, full, picks, col, se, n):
    extra = np.zeros((len(se), len(FIELDS)))
    dev = np.sqrt(np.column_stack((f.full_var[full], f.short_var[picks[:, n - 3 :], col])))
    observed(extra, *obs[1], np.asarray(f.sizes), f.p[full], col, np.round(dev, 10), se, n)
    return np.round(extra, 8)
