"""Prespecified comparison sets, measurement counts and independent seed streams."""

import margin48_external as prior
from margin48_method import OUT as PRIOR

OUT = PRIOR.parent / "select48"
COHORTS = {**prior.COHORTS, "additional": ("low6_middle11_upper3", "low7_middle3_upper10")}
CHANGES = tuple(name for group in COHORTS.values() for name in group)
SEEDS = {"fresh": 20605011, "confirm": 20605021}
CELLS = prior.CELLS
DEFER = ((0.4, 36), (0.2, 36))


def seed(name, sample):
    return (SEEDS[sample] + CHANGES.index(name) * 20) * 100
