"""Paired interval comparisons with shared draws and identical point estimates."""

import numpy as np

import blend48 as rule
import flex48_batch as baseline
import flex48_design as design
import radius48 as old


class Survey(design.Survey):
    def calculate(self, pilots, labels, w, left, q, scores, noise, n, b):
        stats = super().calculate(pilots, labels, w, left, q, scores, noise, n, b)
        if len(self.sizes) < 3:
            return stats, None
        data = np.column_stack((self.y[pilots], scores))
        groups = np.column_stack((self.labels[pilots], labels))
        means, variances = [], []
        for g in range(len(self.sizes)):
            mask = groups == g
            k = mask.sum(1)
            mean = (data * mask).sum(1) / k
            means.append(mean)
            variances.append((((data - mean[:, None]) ** 2) * mask).sum(1) / np.maximum(k - 1, 1))
        var = np.column_stack(variances)
        largest = var.argmax(1)
        rest = np.column_stack(means)[np.arange(len(means)) != largest[:, None]].reshape(len(data), -1)
        sd = np.sqrt(design.observed_var(data, 1, 1))
        denom = np.where(sd > 0, sd, 1)
        maximum = var.max(1)
        tol = 1e-12 * np.maximum(sd**2, maximum)
        unique = ((maximum[:, None] - var) <= tol[:, None]).sum(1) == 1
        ok = (sd > 0) & unique & (min(self.sizes) >= 2)
        return stats, (np.sqrt(np.median(var, axis=1)) / denom, rest.std(1) / denom, ok)


def clip(x):
    return np.clip(x, 0, 1)


def radii(survey, stats, features, n, b):
    _, B, W, P = stats
    ratio = np.divide(B, P, out=np.zeros_like(B), where=P > 0)
    gap = clip(3 - 4 * ratio)
    base = old.multiplier(survey.N, n, b, 0)
    z = old.multiplier(survey.N, n, b, gap)
    se = np.sqrt(np.maximum(B, P) + W)
    radius = z * se
    u = cut = guard = 0.0
    if features is not None:
        spread, separation, ok = features
        u, cut, guard = (
            np.where(ok & (P > 0), x, 0.0)
            for x in rule.weights(survey.N, n, b, ratio, spread, separation, clip)
        )
    elif len(survey.sizes) == 1 and b == n:
        cut = 1 - rule.SINGLE
    adjusted_se = np.sqrt(B + (1 - 0.9 * u) * np.maximum(0.0, P - B) + W)
    balanced = (z - u * (z - base)) * adjusted_se
    return {
        "radius48": radius,
        "base_only": base * se,
        "no_pool": z * np.sqrt(B + W),
        "pool_relief": balanced,
        "no_guard": balanced * (1 - cut),
        "blend48": balanced * (1 - cut + guard),
    }


def paired(survey, ids, n, b, rng, controls):
    (stats, features), _ = survey.draw(ids, n, b, rng, check=True)
    return {
        k: baseline.interval(stats[0], h)
        for k, h in radii(survey, stats, features, n, b).items()
        if controls or k in ("radius48", "blend48")
    }
