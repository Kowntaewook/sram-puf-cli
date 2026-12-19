"""Fixed points and matched width comparisons for the two XMC panels."""

import argparse
from typing import ClassVar

from margin48_method import OUT, SCALE
from taper48_study import FACTOR, Taper, prev, run


class Margin:
    seeds: ClassVar[dict[str, int]] = {"fresh": 20504011, "confirm": 20504021}
    tail: ClassVar[dict[str, int]] = {"fresh": 20504031, "confirm": 20504041}
    methods = ("joint", "taper", "margin")
    width_scales: ClassVar[dict[str, float]] = {"taper": FACTOR, "margin": FACTOR * SCALE}
    folder = OUT

    @staticmethod
    def adjustments(x, radius):
        point = Taper.adjustments(x, radius)[-1]
        return point, point, point


def write(name, rows):
    prev.write(name, list(rows), folder=OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    run(parser.parse_args().workers, Margin)
