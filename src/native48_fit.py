"""Fit source-only summaries on original scores and a separate simulation weight."""

import argparse
from pathlib import Path

import numpy as np

import native48 as rule
import order48_study as old


def mix(p, scheme):
    # Source-only linear proposals on uniform samples. No stop or test data.
    x = old.prev.previous.compress(p)
    a, _ = old.base.prev.draw(len(p), 43101000 + old.rule.SCHEMES.index(scheme), 20000)
    ids = a[:, :36]
    low = x.min(1)[ids].min(1)
    delta = x.mean(1)[ids] - low[:, None]
    mask = (delta > rule.prior.LOW) & (delta < rule.prior.HIGH)
    n = mask.sum(1)
    use = n >= rule.prior.SUPPORT
    if not use.any():
        raise ValueError("No supported source windows.")
    band = low + rule.prior.ratios(scheme)[0] * (delta * mask).sum(1) / np.maximum(n, 1)
    order = old.fit.descriptors(old.fit.scores(x), ids) @ np.array(old.rule.weights(scheme, 36))
    e = band[use] - x.mean()
    v = order[use] - band[use]
    return float(np.clip(-(e @ v) / max(1e-15, v @ v), 0, 1) / 2)


def fit_one(p, scheme):
    if p.shape != (345, 36) or scheme not in old.rule.SCHEMES or not np.isfinite(p).all():
        raise ValueError("Invalid training frame.")
    y = p.mean(1)
    band = y[(y > rule.LOW) & (y < rule.HIGH)]
    if not len(band):
        raise ValueError("No source band.")
    return {
        "scheme": scheme,
        "mean_pct": y.mean(),
        "band_pct": band.mean(),
        "band_n": len(band),
        "moment": np.mean([rule.moment(v) for v in y]),
        "mix": mix(p, scheme),
    }


def fit(frames):
    return [fit_one(p, s) for p, s in zip(frames[:2], old.rule.SCHEMES, strict=True)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    frames = old.base.prev.authentimem(parser.parse_args().auth)[1:]
    old.prev.write("fit", fit(frames), folder=rule.OUT)
