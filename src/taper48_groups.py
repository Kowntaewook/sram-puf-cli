"""Historical stop cells and reference methods, independent of replay seeds."""

from functools import cache

import joint48_report as previous
from joint48_external import COHORTS


@cache
def labels():
    old = previous.labels()
    cells = previous.prior.external_cells(previous.read("external"))
    groups = {}
    for name, cohort, ref in (
        ("loss13", "known", "stable"),
        ("loss7", "unseen", "stable"),
        ("loss11", "known", "partial"),
    ):
        groups[name] = {
            key
            for key, block in cells.items()
            if key[0] in COHORTS[cohort]
            and key[3] != "all"
            and (name != "loss11" or key in old["loss15"])
            and previous.counts([block], "joint", ref)[1]
        }
    if [len(v) for v in groups.values()] != [13, 7, 11] or len(set.union(*groups.values())) != 31:
        raise ValueError("The three tracked sets changed.")
    return {**groups, **old}
