"""Fresh XMC replays. Residual fitting is restricted to the external panel."""

import argparse
from typing import ClassVar

from margin48_study import FACTOR, SCALE, Margin, prev, run
from shrink48_design import OUT


class Shrink(Margin):
    seeds: ClassVar[dict[str, int]] = {"fresh": 20704011, "confirm": 20704021}
    tail: ClassVar[dict[str, int]] = {"fresh": 20704031, "confirm": 20704041}
    methods = ("taper", "select", "shrink")
    width_scales: ClassVar[dict[str, float]] = {
        "taper": FACTOR,
        "shrink": FACTOR * SCALE,
        "select": FACTOR * SCALE,
    }
    folder = OUT


def write(name, rows):
    prev.write(name, list(rows), folder=OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    run(parser.parse_args().workers, Shrink)
