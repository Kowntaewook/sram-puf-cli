"""Recover the selected XMC weights from historical assignments and the previous replay."""

import numpy as np
from scipy.optimize import minimize

import residual48_report as report
from residual48_fit import COLUMNS, PANELS, by_cell, groups, models, moments, pilot
from strata48_method import TERMS

names = groups()
keys = sorted(names['total'], key=str)


def mask(g):
    return np.array([k in names[g] for k in keys])


def worst():
    return np.array([k[0] == 'XMC2016_block_02' for k in keys])


def gapmask(b):
    dif = np.zeros((2, 10, 2, 176))
    core = mask('core128')
    for i, s in enumerate(PANELS):
        for j in range(10):
            train = mask(s) & core & (b[2 * j + 3, :, 1] != 0)
            dif[i, j, 0, ~mask(s) & core] = -1 / 64
            dif[i, j, 1, train] = 1 / train.sum()
    return dif


def train(base, ref, mean, cross, quad, strength=2, reg=0.0006, pen=700):
    dif = gapmask(base)
    groups = [
        worst(),
        mask('loss4'),
        mask('total'),
        mask('core128'),
        mask('prior106'),
        *(mask(p) for p in PANELS),
    ]
    g = np.asarray(groups, float)
    g /= g.sum(1)[:, None]
    w = np.array([0.02, 0.08, 0.8, 0.2, 0.15, 0.3, 0.3])[:, None] * [1.0, 3.0]

    def gap(y):
        return np.einsum('mijk,ijkp->mip', dif, y[2:].reshape(10, 2, 176, 2))

    a = abs(base) * 1000
    b = abs(ref) * 1000
    b[0, worst()] = a[0, worst()]
    mean_bound = abs(gap(b)).mean(1) - [0.13, 0.46]
    max_bound = np.minimum(abs(gap(a)).max(1), abs(gap(b)).max(1)) - [0.24, 0.62]

    def objective(u):
        db = mean @ u
        dm = 2 * cross @ u + 0.001 * np.einsum('ijk,j,k->i', quad, u, u)
        bias = base[:, :, 0] * 1000 + db
        rmse = np.sqrt(np.maximum(1.0, (base[:, :, 1] * 1000) ** 2 + 1000 * dm))
        val = np.stack([abs(bias), rmse], 2)
        ov = gap(val)
        v = val - b
        weights = np.zeros_like(v)
        loss = 0.0
        for i, s in enumerate((v[0], v[2::2].mean(0))):
            d = g @ s
            z = g.T @ (w + 4 * np.maximum(d + 0.30, 0))
            inc = np.maximum(s, 0)
            joint = np.maximum(np.minimum(s[:, 0], s[:, 1]), 0)
            loss += (
                (d * w + 2 * np.maximum(d + 0.30, 0) ** 2).sum()
                + 0.30 * (inc**2).mean()
                + pen * (joint**2).mean()
            )
            z += 0.6 * inc / inc.size
            z[np.arange(176), s.argmin(1)] += 2 * pen * joint / 176
            if i:
                weights[2::2] = z / 10
            else:
                weights[0] = z
        peak = np.maximum(abs(ov) - max_bound[:, None, :], 0)
        avg = np.maximum(abs(ov).mean(1) - mean_bound, 0)
        loss += strength * (36 * (peak**2).sum() + 26 * (avg**2).sum())
        grad = strength * np.sign(ov) * (72 * peak + 5.2 * avg[:, None, :])
        weights[2:] += np.einsum('mijk,mip->ijkp', dif, grad).reshape(20, 176, 2)
        grad = (weights[:, :, 0] * np.sign(bias)).sum(0) @ mean + np.einsum(
            'ki,kij->j', weights[:, :, 1] * 1000 / rmse, cross + 0.001 * quad @ u
        )
        return loss + reg * (u @ u), grad + 2 * reg * u

    res = minimize(objective, np.zeros(mean.shape[1]), jac=True, method='L-BFGS-B', options=dict(maxiter=400))
    return res.x.round(2)


def hist():
    test = by_cell(report.read('complete', True) + report.read('deletion', True), 'pooled')
    train = by_cell(report.read('training', True), 'pooled')
    return np.array(
        [
            [
                [
                    [bank[o, *k][m][c] if (o, *k) in bank else 0.0 for c in ('bias_pp', 'rmse_pp')]
                    for k in keys
                ]
                for o in models()[PANELS[0]]
                for bank in (test, train)
            ]
            for m in ('protected', 'residual')
        ]
    )


def fit(data):
    base, ref = hist()
    _, mean, cross, quad, loc, sd = moments(data, keys)
    # The pilot archived these moments as C-contiguous arrays before optimization.
    u = train(base, ref, mean, np.ascontiguousarray(cross), quad)
    return [(i, l, s, w) for i, l, s, w in zip(COLUMNS, loc, sd, u, strict=True) if w]


if __name__ == '__main__':
    pilot.SIZE = 2800
    result = fit(pilot.pilot(keys))
    np.testing.assert_allclose(result, TERMS, rtol=0.0, atol=1e-10)
    print('Reproduced XMC terms', len(result))
