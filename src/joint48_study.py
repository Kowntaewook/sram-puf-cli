"""Replay the paired XMC experiment with the original sampling and invoicing code."""

import argparse
from typing import ClassVar

import joint48_method as rule
from response48_study import Response, prev, run


class Joint:
    seeds: ClassVar[dict[str, int]] = {'fresh': 20304011, 'confirm': 20304021}
    tail: ClassVar[dict[str, int]] = {'fresh': 20304031, 'confirm': 20304041}
    methods = ('shift', *rule.METHODS)
    folder = rule.OUT

    @staticmethod
    def adjustments(x, radius):
        _, shift, base = Response.adjustments(x, radius)
        return shift, base, base + rule.increment(x.T, radius, base - shift)


class Scaled(Joint):
    seeds: ClassVar[dict[str, int]] = {'fresh': 20304611, 'confirm': 20304621}
    tail: ClassVar[dict[str, int]] = {'fresh': 20304631, 'confirm': 20304641}
    folder = rule.OUT / 'scaled'

    @staticmethod
    def adjustments(x, radius):
        _, shift, base = Response.adjustments(x, radius)
        return shift, base, base + rule.SCALE * rule.increment(x.T, radius, base - shift)


def write(name, rows, scaled=False):
    prev.write(name, rows, folder=Scaled.folder if scaled else Joint.folder)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--scaled', action='store_true')
    args = parser.parse_args()
    run(args.workers, Scaled if args.scaled else Joint)
