"""Compare the same scaled XMC point at the original and reduced widths."""

import argparse
from typing import ClassVar

from joint48_study import Scaled, prev, run
from taper48_method import FACTOR, OUT


class Taper:
    seeds: ClassVar[dict[str, int]] = {'fresh': 20401011, 'confirm': 20401021}
    tail: ClassVar[dict[str, int]] = {'fresh': 20401031, 'confirm': 20401041}
    methods = ('response', 'joint', 'taper')
    width_scales: ClassVar[dict[str, float]] = {'taper': FACTOR}
    folder = OUT

    @staticmethod
    def adjustments(x, radius):
        _, response, point = Scaled.adjustments(x, radius)
        return response, point, point


def write(name, rows):
    prev.write(name, list(rows), folder=OUT)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    run(parser.parse_args().workers, Taper)
