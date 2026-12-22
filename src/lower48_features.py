"""Contrasts of short and complete measurements on boards in the same group."""

from math import sqrt

FIELDS = (
    "pooled",
    "quiet_groups",
    "noisy_groups",
    "noisy_rows",
    "broad_rows",
    "positive",
    "negative",
    "peak",
    "trough",
    "power",
    "uncertainty",
    "asymmetry",
)


def contrasts(sizes, groups, scores, noise, n, se):
    """Shared scalar kernel. Scores and noise have one entry per measured board."""
    if se <= 0:
        return (0.0,) * 12
    g = len(sizes)
    pilots = [0] * g
    count = [0] * g
    seen = [0] * g
    total = [0.0] * g
    sq = [0.0] * g
    err = [0.0] * g
    for j in range(48):
        i = groups[j]
        seen[i] += 1
        if j < 3:
            pilots[i] += 1
        if j < n:
            count[i] += 1
            total[i] += scores[j]
            sq[i] += scores[j] * scores[j]
            err[i] += noise[j]
    a = b = c = d = e = f = h = u = v = power = uncertainty = asymmetry = 0.0
    scale = se * sum(sizes)
    for j in range(n, 48):
        i = groups[j]
        t = count[i]
        if t < 2:
            continue
        weight = (sizes[i] - pilots[i]) / (seen[i] - pilots[i]) / scale
        var = max(0.0, (sq[i] - total[i] * total[i] / t) / (t - 1))
        w = err[i] / t
        r = noise[j]
        residual = (scores[j] - total[i] / t) * weight
        # Different reliability weights for the same signed contrast.
        eps = 1e-12 + se * se * 0.01
        a += residual
        b += residual * w / (w + var + eps)
        c += residual * w / (w + 0.05 * var + eps)
        d += residual * r / (r + var + eps)
        e += residual * r / (r + 0.05 * var + eps)
        f += max(0.0, residual)
        h += min(0.0, residual)
        u = max(u, residual)
        v = min(v, residual)
        power += residual * residual
        uncertainty += w * weight * weight
        asymmetry += residual * (r - w) / (r + w + eps)
    return a, b, c, d, e, f, h, u, v, sqrt(power), sqrt(uncertainty), asymmetry
