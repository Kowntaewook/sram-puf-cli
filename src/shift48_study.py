"""Replay the paired XMC experiment with the original sampling and invoicing code."""

import argparse
from typing import ClassVar

import shift48_method as rule
from variance48_study import Variance, prev, run


class Shift:
    seeds: ClassVar[dict[str, int]] = {'fresh': 20301811, 'confirm': 20301821}
    tail: ClassVar[dict[str, int]] = {'fresh': 20301831, 'confirm': 20301841}
    methods = ('strata', *rule.METHODS)
    folder = rule.OUT

    @staticmethod
    def adjustments(x, radius):
        _, strata, base = Variance.adjustments(x, radius)
        return strata, base, base + rule.increment(x.T, radius)


def write(name, rows):
    prev.write(name, rows, folder=rule.OUT)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    run(parser.parse_args().workers, Shift)
