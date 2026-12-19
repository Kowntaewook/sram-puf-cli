"""Fresh XMC replays. Selection is restricted to the external panel."""

import argparse
from typing import ClassVar

from margin48_study import FACTOR, SCALE, Margin, prev, run
from select48_design import OUT


class Select(Margin):
    seeds: ClassVar[dict[str, int]] = {"fresh": 20604011, "confirm": 20604021}
    tail: ClassVar[dict[str, int]] = {"fresh": 20604031, "confirm": 20604041}
    methods = ("taper", "margin", "select")
    width_scales: ClassVar[dict[str, float]] = {
        "taper": FACTOR,
        "margin": FACTOR * SCALE,
        "select": FACTOR * SCALE,
    }
    folder = OUT


def write(name, rows):
    prev.write(name, list(rows), folder=OUT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    run(parser.parse_args().workers, Select)
