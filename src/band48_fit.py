"""Estimate two calibration ratios per source using ordinary full-frame scores."""

import argparse
from pathlib import Path

import numpy as np

import band48 as rule
import order48_fit as old


def fit_one(pairs, scheme):
    if (
        scheme not in rule.prior.SCHEMES
        or pairs.shape != (345, 36)
        or not np.isfinite(pairs).all()
    ):
        raise ValueError("Invalid training data.")
    p = old.align.prev.previous.compress(pairs)
    r = {"scheme": scheme}
    for name, scores in [("mean", p.mean(1)), ("median", np.median(p, axis=1))]:
        x = scores - p.min()
        band = x[(x > rule.LOW) & (x < rule.HIGH)]
        if len(band) < rule.SUPPORT:
            raise ValueError("Insufficient calibration support.")
        r[name + "_size"] = len(band)
        r[name + "_ratio"] = x.mean() / band.mean()
    return r


def calibrate(frames):
    return [fit_one(p, s) for p, s in zip(frames[:2], rule.prior.SCHEMES, strict=True)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    args = parser.parse_args()
    rows = calibrate(old.base.prev.authentimem(args.auth)[1:])
    old.align.prev.write("ratios", rows, folder=rule.OUT)
