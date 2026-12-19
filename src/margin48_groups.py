"""Fixed loss groups by full composition, window, target and stop key."""

from functools import cache

import taper48_report as past


@cache
def labels():
    cells = past.history.prior.external_cells(past.read("external"))
    keys = {k for k in cells if k[-1] in past.STOPS}
    old = past.labels()

    def losses(ref):
        return {k for k in keys if past.counts([cells[k]], "taper", ref)[1]}

    large = losses("joint")
    remaining = losses("partial") & old["loss11"]
    gains = {k for k in keys if past.counts([cells[k]], "taper", "joint")[0]}
    if (len(keys), len(large), len(remaining), len(gains)) != (408, 47, 8, 143) or large & remaining:
        raise ValueError("Previous paired groups changed.")
    return {"loss47": large, "loss8": remaining, "prior143": gains, **old}


RISK = ((0.5, 24), (0.5, 36), (0.3, 48), (0.2, 48))
