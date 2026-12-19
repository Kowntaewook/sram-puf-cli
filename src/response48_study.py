"""Replay the paired XMC experiment with the original sampling and invoicing code."""

import argparse
from typing import ClassVar

import response48_method as rule
from shift48_study import Shift, prev, run


class Response:
    seeds: ClassVar[dict[str, int]] = {'fresh': 20302911, 'confirm': 20302921}
    tail: ClassVar[dict[str, int]] = {'fresh': 20302931, 'confirm': 20302941}
    methods = ('variance', *rule.METHODS)
    folder = rule.OUT

    @staticmethod
    def adjustments(x, radius):
        _, variance, base = Shift.adjustments(x, radius)
        return variance, base, base + rule.increment(x.T, radius, base - variance)


def write(name, rows):
    prev.write(name, rows, folder=rule.OUT)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    run(parser.parse_args().workers, Response)
