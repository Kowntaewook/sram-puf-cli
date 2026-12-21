"""Repeated-window calibration on the same AuthentiMem panel of 345 boards."""

import csv
from functools import cache
from math import fsum, isfinite
from statistics import fmean, median

import band48 as prior
from portable48_method import summarize

OUT = prior.OUT.parent / "native48"
VIEWS = (
    "summary",
    "raw",
    "diagnosis",
    "compressed",
    "changes",
    "ablation",
    "fit",
    "paired",
    "cost",
    "archive",
    "width",
    "stress",
    "sensitivity",
    "slices",
)
LOW, HIGH = 1.5, 3.0
PSEUDO = 24
PROMINENCE = 0.05
MAX_DELTA = 1.0


def read(view):
    if view not in VIEWS:
        raise ValueError("Unknown report.")
    with (OUT / (view + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


@cache
def params(scheme):
    if scheme not in prior.prior.SCHEMES:
        raise ValueError("Choose the source window in advance.")
    (row,) = [r for r in read("fit") if r["scheme"] == scheme]
    values = tuple(float(row[k]) for k in ("mean_pct", "band_pct", "moment", "mix"))
    if not all(map(isfinite, values)) or not (
        0 < values[1] < values[0] and values[2] > 0 and 0 <= values[3] <= 0.5
    ):
        raise ValueError("Invalid calibration.")
    return values


def moment(x):
    return min(9.0, max(0.0, x)) ** 2.5


def profile(p):
    incident = [fmean(p[i] for i in group) for group in prior.INCIDENT]
    top = max(incident)
    vote = -1
    if top - median(incident) > PROMINENCE and sum(top - v < 1e-12 for v in incident) == 1:
        vote = incident.index(top)
    y = fmean(p)
    # Full mean minus the mean over the 28 pairs excluding each record.
    return y, vote, [(v - y) / 3.5 for v in incident]


def predict(rows, cal):
    mu, band, power, _ = cal
    n = len(rows)
    votes = [sum(v == j for _, v, _ in rows) for j in range(9)]
    peak = votes.index(max(votes))
    flag = 3 * votes[peak] >= n and votes.count(votes[peak]) == 1
    delta = [d[peak] if flag else 0.0 for y, v, d in rows]
    core = [y - d for (y, _, _), d in zip(rows, delta, strict=True)]
    use = [x for x in core if LOW < x < HIGH]
    update = (mu / band) * fsum(x - band for x in use) / (PSEUDO + len(use))
    factor = power / max(1.0, fmean(map(moment, core)))
    shift = min(MAX_DELTA, max(0.0, fmean(delta) * factor))
    return mu + update + shift, peak + 1 if flag else 0, votes[peak], shift, len(use)


def calculate(data, total, target, stop, *, scheme):
    # This entry point is for a historical follow-up on the calibrated panel.
    # No score, identifier or moment from the unmeasured target boards enters.
    out = prior.calculate(data, total, target, stop, scheme=scheme)
    before = out["verification_pct"]
    out.update(band48_pct=before, native_used=False)
    if total != 345 or out["choice"] != "balanced":
        return out
    raw, index, votes, shift, count = predict(
        [profile(r["pairs_pct"]) for r in data["prefix"]], params(scheme)
    )
    lo, hi = out["lower_pct"], out["upper_pct"]
    if index:
        width = hi - lo
        lo = min(100 - width, max(0.0, raw - width / 2))
        hi = lo + width
    point = min(hi, max(lo, raw))
    out["previous_balanced_weight"] = out.pop("balanced_weight")
    out.update(
        summarize(point, lo, hi),
        method="native48",
        choice="peak" if index else "reference",
        prior_choice="balanced",
        native_used=True,
        clipped=point != raw,
        conditional_center_pct=(lo + hi) / 2,
        interval_shift_pp=(lo + hi) / 2 - point,
        record_peak=index,
        record_votes=votes,
        record_shift_pp=shift,
        band_size=count,
        scope_note="Uses a pre-existing reference from the same 345 boards. No extra reads.",
    )
    return out


def compressed(data, total, target, stop, *, scheme):
    out = prior.calculate(data, total, target, stop, scheme=scheme)
    before = out["verification_pct"]
    out.update(band48_pct=before, native_used=False)
    if total == 345 and out["choice"] == "band_mean":
        weight = params(scheme)[3]
        point = before + weight * (out["order48_pct"] - before)
        out.update(
            verification_pct=point,
            method="native48",
            choice="mixture",
            native_used=True,
            mix=weight,
            interval_shift_pp=out["conditional_center_pct"] - point,
            scope_note="Separate 0.50 pp simulation. Endpoints and charges unchanged.",
        )
    return out


if __name__ == "__main__":
    prior.prior.main(
        views=VIEWS, reader=read, calculator=calculate, description=__doc__, compressed=compressed
    )
