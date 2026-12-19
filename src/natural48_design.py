"""Evaluation groups fixed before the new draws were scored."""

from pool48_design import CHANGES as ESTABLISHED
from pool48_design import COHORTS as PREVIOUS
from pool48_design import OUT as PRIOR

OUT = PRIOR.parent / "natural48"
KNOWN = PREVIOUS["known"]
METHODS = ("taper", "select", "shrink", "guard", "offset", "early", "late", "natural")
COMPARED = ("shrink", "guard", "natural")
SCHEMES = ("refit", "double")


def schemes(name):
    if name not in KNOWN:
        return ()
    return SCHEMES[:1] if name == "middle20" else SCHEMES


def write(name, rows):
    from residual48_study import write as save

    save(name, list(rows), folder=OUT)


EXTRA = {"balanced12": (4, 4, 4), "balanced28": (9, 10, 9)}
CHANGES = (*ESTABLISHED, *EXTRA)
SEEDS = {"fresh": 21005011, "confirm": 21005021}


def seed(name, sample):
    return (SEEDS[sample] + 20 * CHANGES.index(name)) * 100
