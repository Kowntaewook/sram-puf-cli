"""Reproduce the incremental fit from the historical pilot. No new evaluation assignments."""

import numpy as np
from scipy.optimize import minimize

import response48_method as response
import response48_report as report
import shift48_method as last
import variance48_method as previous
from joint48_method import TERMS, extra
from variance48_fit import (
    PANELS,
    by_cell,
    estimates,
    gapmask,
    keys,
    mask,
    models,
    moments,
    pilot,
)


def history():
    test = by_cell(report.read('complete') + report.read('deletion'), 'pooled')
    train = by_cell(report.read('training'), 'pooled')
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
            for m in ('shift', 'response')
        ]
    )


def masks(a, b):
    losses = (abs(b[0]) > abs(a[0])).all(1)
    wins = (abs(b[0]) < abs(a[0])).all(1)
    return [
        losses,
        wins,
        mask('total'),
        mask('core128'),
        np.array([k[0] == 'XMC2015_block_02' for k in keys]),
        np.array([k[0] == 'XMC2016_block_02' for k in keys]),
        np.array([k in report.groups()['loss11'] for k in keys]),
        np.array([k in report.groups()['loss8'] for k in keys]),
        np.array([k in report.groups()['loss2'] for k in keys]),
        *(mask(p) for p in PANELS),
    ]


def train(ref, base, mean, cross, quad, pen=50.0, reg=0.002, strength=40.0, vpen=5.0):
    dif = gapmask(base)
    marks = masks(ref, base)
    fix = marks[0]
    g = np.asarray(marks, float)
    g /= g.sum(1)[:, None]
    w = np.array([0.04, 0.42, 2.4, 0.4, 0.1, 0.05, 0.14, 0.12, 0.14, 0.24, 0.24])[:, None] * [1.35, 3.8]

    def gap(y):
        return np.einsum('mijk,ijkp->mip', dif, y[2:].reshape(10, 2, 176, 2))

    b = abs(base) * 1000
    mean_bound = abs(gap(b)).mean(1) - [0.12, 0.14]
    max_bound = abs(gap(b)).max(1) - [0.18, 0.23]
    target = np.maximum(
        b[0, fix, 1] ** 2 - b[0, fix, 0] ** 2 - (ref[0, fix, 1] ** 2 - ref[0, fix, 0] ** 2) * 1e6, 0
    )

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
            z = g.T @ (w + 4 * np.maximum(d + 0.12, 0))
            inc = np.maximum(s, 0)
            joint = np.maximum(np.minimum(s[:, 0], s[:, 1]) + 0.078, 0)
            loss += (
                (d * w + 2 * np.maximum(d + 0.12, 0) ** 2).sum()
                + 0.30 * (inc**2).mean()
                + pen * (joint**2).mean()
            )
            z += 0.6 * inc / inc.size
            z[np.arange(176), s.argmin(1)] += 2 * pen * joint / 176
            cost = np.maximum(s[fix] + [0.65, 0.5], 0)
            loss += 20.0 * (cost**2).mean()
            z[fix] += 40.0 * cost / cost.size
            # Guard each earlier cell in full training and in the average over ten omissions.
            for ix in (marks[4], marks[5], marks[6], marks[7], marks[8]):
                guard = np.maximum(s[ix] + [0.08, 0.07], 0.0)
                loss += 45 * (guard**2).mean()
                z[ix] += 90 * guard / guard.size
            if i:
                weights[2::2] = z / 10
            else:
                weights[0] = z
        # Only the pilot change in variance is added to the historical control.
        delta = 1000 * dm[0, fix] - (bias[0, fix] ** 2 - b[0, fix, 0] ** 2)
        scale = 2 * b[0, fix, 1]
        excess = np.maximum((delta + target) / scale + 0.05, 0)
        loss += vpen * (excess**2).mean()
        slope = 4 * vpen * excess / len(excess) / scale
        weights[0, fix, 1] += slope * rmse[0, fix]
        weights[0, fix, 0] -= slope * abs(bias[0, fix])
        peak = np.maximum(abs(ov) - max_bound[:, None, :], 0)
        avg = np.maximum(abs(ov).mean(1) - mean_bound, 0)
        loss += strength * ((peak**2).sum() + (avg**2).sum())
        grad = strength * np.sign(ov) * (2 * peak + 0.2 * avg[:, None, :])
        weights[2:] += np.einsum('mijk,mip->ijkp', dif, grad).reshape(20, 176, 2)
        grad = (weights[:, :, 0] * np.sign(bias)).sum(0) @ mean + np.einsum(
            'ki,kij->j', weights[:, :, 1] * 1000 / rmse, cross + 0.001 * quad @ u
        )
        return loss + reg * (u @ u), grad + 2 * reg * u

    res = minimize(objective, np.zeros(mean.shape[1]), jac=True, method='L-BFGS-B', options={'maxiter': 400})
    return res.x.round(2)


def prep(data):
    x, half, anchor = estimates(data)
    delta = last.increment(x, half)
    correction = response.increment(x, half, delta)
    e = anchor + previous.prev.correction(x, half) + previous.increment(x, half) + delta + correction
    x = np.concatenate(
        (x, np.array(response.interactions(x, delta / half)), np.array(extra(x, correction / half)))
    )
    cols = [0, *range(4, x.shape[0])]
    return cols, moments(x, e, cols)


def fit(data):
    cols, (mean, cross, quad, loc, sd) = prep(data)
    u = train(*history(), mean, cross, quad, 1150, 0.002, 55, 20)
    return [(i, l, s, w) for i, l, s, w in zip(cols, loc, sd, u, strict=True) if w]


if __name__ == '__main__':
    pilot.SIZE = 2800
    result = fit(pilot.pilot(keys))
    np.testing.assert_allclose(result, TERMS, rtol=0.0, atol=1.0e-10)
    print('Reproduced XMC coefficients', len(result))
