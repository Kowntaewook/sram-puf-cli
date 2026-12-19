"""Replay label-free estimators on the original assignments and perturbed frames."""

import argparse
from collections import defaultdict
from pathlib import Path
from typing import ClassVar

import numpy as np

import strata48_replay as prior
import variance48_external as rule
from variance48_study import write


def extra(y, z, total, t, k, followup=False):
    """Only the reached triples, original reservation means and plan are visible."""
    n = rule.PREFIX[t]
    obs = np.column_stack((y, z[:, n:]))
    mean = obs.mean(1, keepdims=True)
    sd = obs.std(1, keepdims=True)
    score = (obs - mean) / np.where(sd > 1e-12, sd, 1.0)
    skew = np.clip((score**3).mean(1), -1.0, 1.5)
    delta = prior.block_change(z, t, k)
    for name, point, offset, half in rule.estimates(
        y.mean(1),
        delta,
        obs.std(1, ddof=1),
        skew,
        (y < 1).mean(1),
        ((y >= 1) & (y < 3)).mean(1),
        (y >= 9).mean(1),
        (obs < 0.1).mean(1),
        total,
        t,
        k,
    ):
        if name == "partial" and not followup:
            continue
        h = np.full(len(y), half)
        yield name, point, point + offset, h
        yield name + '_stop', point + offset, point + offset, h


def stress(frames):
    """Test prior mismatch. Remove a random half of one band and retain distinct chips."""
    rows = []
    for i, (f, x) in enumerate(frames):
        for j, (name, mask) in enumerate((('thin_low', f < 1), ('thin_high', f >= 9))):
            rng = np.random.default_rng(20301671 + 2 * i + j)
            keep = np.ones(len(f), bool)
            ids = rng.permutation(np.flatnonzero(mask))
            keep[ids[: len(ids) // 2]] = False
            size = int(keep.sum())
            boards, cols = prior.prev.draw(size, 20301681 + 2 * i + j, 20000)
            for t, n in rule.PREFIX.items():
                by_method = defaultdict(lambda: np.zeros(10))
                used = 0
                for k, m, v in prior.evaluate(
                    f[keep], x[keep], np.array([size]), boards, cols, t, extra=extra
                ):
                    if m == 'blocks':
                        used += int(v[0]) * max(k, n)
                    if m in ('blocks', 'shape', 'bands'):
                        by_method[m] += v
                for m, (count, hits, invalid, bias, sq, width, *_) in by_method.items():
                    rows.append(
                        {
                            "panel": prior.LABELS[i],
                            "change": name,
                            "total": size,
                            "target": t,
                            "method": m,
                            "trials": int(count),
                            "hits": int(hits),
                            "invalid": int(invalid),
                            "coverage_pct": 100 * hits / count,
                            "bias_pp": bias / count,
                            "rmse_pp": np.sqrt(sq / count),
                            "width_pp": width / count,
                            "boards": used / count,
                        }
                    )
    write('stress', rows)


class Anonymous:
    seeds: ClassVar[dict[str, int]] = {"fresh": 20301611, "confirm": 20301621}
    methods = tuple(m + s for m in ('shape', 'bands') for s in ('', '_stop'))
    extra = staticmethod(extra)
    stress = staticmethod(stress)
    write = staticmethod(write)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    prior.run(args.data, args.workers, 'adaptive', Anonymous)
