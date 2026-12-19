"""Prespecified comparison sets, measurement counts and independent seed streams."""

import select48_design as prior
from select48_design import OUT as PRIOR

OUT = PRIOR.parent / "shrink48"
COHORTS = {**prior.COHORTS, "probe": ("low1_middle10_upper9", "low10_middle9_upper1")}
CHANGES = tuple(name for group in COHORTS.values() for name in group)
SEEDS = {"fresh": 20705011, "confirm": 20705021}
CELLS = prior.CELLS


def seed(name, sample):
    return (SEEDS[sample] + CHANGES.index(name) * 20) * 100
