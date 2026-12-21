"""Vectorized version of the current-survey rule. One row per assignment."""

from functools import lru_cache
from itertools import combinations

import numpy as np

import flex48 as rule


@lru_cache(4)
def triples(N):
    return np.array(list(combinations(range(N), 3)), dtype=np.int32)


class Survey:
    def __init__(self, data, sizes):
        self.p = data
        self.sizes = rule.frame(sizes)
        self.N = N = sum(self.sizes)
        self.labels = np.repeat(np.arange(len(self.sizes)), self.sizes)
        if data.shape != (N, 36) or not np.isfinite(data).all() or data.min() < 0 or data.max() > 100:
            raise ValueError("Invalid panel.")
        self.y = data.mean(1)
        self.x = data[:, np.asarray(rule.INDEX)].mean(2)
        self.full_var = self.x.var(1)
        self.short_var = data[:, np.asarray(rule.INDEX)].var(2, ddof=1) * (8 / 9)
        self.truth = self.y.mean()
        self.pilots = triples(N)
        self.pilot_y = self.y[self.pilots]
        self.sd = self.pilot_y.std(1, ddof=1)
        self.layouts = {}

    def decisions(self, t):
        k = np.where(self.sd <= t * np.sqrt(24), 24, np.where(self.sd <= t * 6, 36, 48))
        close = np.minimum(abs(self.sd - t * np.sqrt(24)), abs(self.sd - t * 6)) < 1e-10
        for j in np.flatnonzero(close):
            k[j] = rule.decide(self.pilot_y[j].tolist(), t)
        return k

    def layout(self, b):
        if b not in self.layouts:
            rem = np.array(self.sizes) - np.stack(
                [(self.labels[self.pilots] == g).sum(1) for g in range(len(self.sizes))], axis=1
            )
            keys, idx = np.unique(rem, axis=0, return_inverse=True)
            quotas = np.array([rule.allocation(k.tolist(), b) for k in keys])
            self.layouts[b] = (rem, quotas[idx.ravel()])
        return self.layouts[b]

    def draw(self, ids, n, b, rng, check=False):
        pilots = self.pilots[ids]
        ranks = rng.random((len(ids), self.N))
        rows = np.arange(len(ids))
        ranks[rows[:, None], pilots] = 2.0
        order = rng.permuted(np.broadcast_to(np.arange(b - 3), (len(ids), b - 3)), axis=1)
        col = rng.integers(84, size=(len(ids), b - n))
        left, q = (v[ids] for v in self.layout(b))
        offset = 0
        start = np.zeros(len(ids), dtype=int)
        picks = np.empty_like(order)
        for g, m in enumerate(self.sizes):
            order_g = ranks[:, offset : offset + m].argsort(1)
            r, c = np.nonzero(np.arange(m) < q[:, g, None])
            picks[r, start[r] + c] = offset + order_g[r, c]
            start += q[:, g]
            offset += m
        picks = np.take_along_axis(picks, order, 1)
        if check and np.any(np.diff(np.sort(np.column_stack([pilots, picks]), 1), axis=1) == 0):
            raise ValueError("Repeated entry")
        labels = self.labels[picks]
        w = (left / np.maximum(q, 1))[rows[:, None], labels]
        full = picks[:, : n - 3]
        short = picks[:, n - 3 :]
        scores = np.column_stack([self.y[full], self.x[short, col]])
        noise = np.column_stack([self.full_var[full], self.short_var[short, col]])
        return self.calculate(pilots, labels, w, left, q, scores, noise, n, b), (picks, col)

    def calculate(self, pilots, labels, w, left, q, scores, noise, n, b):
        N = self.N
        point = (self.y[pilots].sum(1) + (w * scores).sum(1)) / N
        between = np.zeros(len(point))
        within = np.zeros(len(point))
        for g in range(len(self.sizes)):
            mask = labels == g
            M = left[:, g]
            count = np.maximum(q[:, g], 1)
            mean = (scores * mask).sum(1) / count
            var = (((scores - mean[:, None]) ** 2) * mask).sum(1) / np.maximum(count - 1, 1)
            between += M * (M - count) / count * var / N**2
            short = mask[:, n - 3 :].sum(1)
            within += M * short / count**2 * (noise * mask).sum(1) / N**2
        return (
            point,
            between,
            within,
            scores.var(1, ddof=1) * ((N - 3) / N) ** 2 * (1 / (b - 3) - 1 / (N - 3)),
        )


def intervals(stats, n, b):
    _point, between, within, pool = stats
    critical = rule.multiplier(n, b)
    return {
        "normal": 1.96 * np.sqrt(between + within),
        "no_pool": critical * np.sqrt(between + within),
        "equal_scale": 2.65 * np.sqrt(np.maximum(between, pool) + within),
        "flex48": critical * np.sqrt(np.maximum(between, pool) + within),
    }


def small(values):
    N = values.shape[1]
    point = values.mean((1, 2))
    se = np.sqrt(values.var(2, ddof=1).mean(1) / (N * 6))
    return point, rule.SMALL * se
