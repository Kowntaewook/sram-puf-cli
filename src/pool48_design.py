"""Prespecified comparison sets, measurement counts and independent seed streams."""

import shrink48_design as prior
from shrink48_design import OUT as PRIOR

OUT = PRIOR.parent / "pool48"
COHORTS = {**prior.COHORTS, "test": ("low2_middle2_upper16", "low16_middle2_upper2")}
CHANGES = tuple(name for group in COHORTS.values() for name in group)
SEEDS = {"fresh": 20805011, "confirm": 20805021}
CELLS = prior.CELLS


GUARD_SEEDS = {"fresh": 20905011, "confirm": 20905021}


def seed(name, sample, guard=False):
    seeds = GUARD_SEEDS if guard else SEEDS
    return (seeds[sample] + CHANGES.index(name) * 20) * 100
