"""Fixed assignments and evaluation groups for refit stability."""

from natural48_design import CHANGES as PREVIOUS
from natural48_design import ESTABLISHED, KNOWN, schemes
from natural48_design import OUT as PRIOR

OUT = PRIOR.parent / "robust48"
EXTRA = {
    "less_low": (16, 2, 2, 4),
    "less_upper": (2, 2, 16, 4),
    "less_middle": (2, 16, 2, 4),
    "less_central": (0, 0, 0, 20),
}
CHANGES = (*PREVIOUS, *EXTRA)
SEEDS = {"fresh": 21405011, "confirm": 21405021}
COMPARED = ("guard", "natural", "robust")
FOLD_METHODS = (*COMPARED, "nested")
METHODS = COMPARED + ("shrink", "damped", "shape")
DOUBLE_NAMES = tuple(n for n in KNOWN if len(schemes(n)) == 2)
COHORTS = {
    "established": ESTABLISHED,
    "known": KNOWN,
    "matched": DOUBLE_NAMES,
    "outside_pilot": tuple(c for c in ESTABLISHED if c not in KNOWN),
    "balanced": tuple(c for c in PREVIOUS if c not in ESTABLISHED),
    "challenge": tuple(EXTRA),
    "combined": CHANGES,
}


def seed(name, sample):
    return (SEEDS[sample] + 20 * CHANGES.index(name)) * 100


def write(name, rows):
    from residual48_study import write as save

    save(name, list(rows), folder=OUT)
