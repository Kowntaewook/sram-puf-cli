"""Replay the paired XMC experiment with the original sampling and invoicing code."""

import argparse
import variance48_method as rule
from strata48_study import Strata, run, prev


class Variance:
    seeds = dict(fresh=20301511, confirm=20301521)
    tail = dict(fresh=20301531, confirm=20301541)
    methods = ('refined', *rule.METHODS)
    folder = rule.OUT

    @staticmethod
    def adjustments(x, radius):
        _, refined, base = Strata.adjustments(x, radius)
        return refined, base, base + rule.increment(x.T, radius)


def write(name, rows):
    prev.write(name, rows, folder=rule.OUT)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    run(parser.parse_args().workers, Variance)
