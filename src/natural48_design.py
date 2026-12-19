"""Evaluation groups fixed before the new draws were scored."""

from pool48_design import CHANGES as ESTABLISHED
from pool48_design import COHORTS as PREVIOUS
from pool48_design import OUT as PRIOR

OUT = PRIOR.parent / "natural48"
EXTRA = {"balanced12": (4, 4, 4), "balanced28": (9, 10, 9)}
CHANGES = (*ESTABLISHED, *EXTRA)
SEEDS = {"fresh": 21005011, "confirm": 21005021}


def seed(name, sample):
    return (SEEDS[sample] + 20 * CHANGES.index(name)) * 100
