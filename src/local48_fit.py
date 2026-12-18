"""Refit the local XMC center with the original development allocations."""
import argparse
import json

import numpy as np

import local48_method as rule
import scale48_fit as base


def solve(stats):
    def raw(omit=None):
        train = {k:v for k,v in stats.items() if k[0][8:] != omit}
        return base.full(train, False, mse=.0025, ridge=5e-7)[:rule.old.old.SIZE]
    return {'joint':base.full(stats, mse=.0004, ridge=1e-9), 'raw':raw(),
            **{w:rule.mix(raw(w)) for w in base.WINDOWS}}


def save(stats):
    rule.MODEL.write_text(json.dumps(solve(stats), indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--check', action='store_true', help='Compare a refit to the frozen vectors.')
    args = parser.parse_args()
    stats = base.collect(args.workers)
    if args.check:
        for name, b in solve(stats).items():
            np.testing.assert_allclose(b, rule.models()[name], rtol=1e-6, atol=1e-7)
    else:
        save(stats)
