"""Fresh ordinary assignments for both candidates. Reuse only the unchanged rare strata."""

from functools import partial

from range48_design import CHANGES, COHORTS, matched, rare_draws, schemes
from range48_design import OUT as PRIOR

OUT = PRIOR / "balance"
COMPARED = ("guard", "robust", "balanced")
FOLD_METHODS = (*COMPARED, "range", "natural")
METHODS = FOLD_METHODS
SEEDS = {"fresh": 23405011, "confirm": 23405021}
__all__ = ["CHANGES", "COHORTS", "matched", "rare_draws", "schemes"]


def seed(name, sample):
    return (SEEDS[sample] + 20 * CHANGES.index(name)) * 100


def write(name, rows):
    from residual48_study import write as save

    save(name, list(rows), folder=OUT)


def predictions(y, z, total, t, k, fold=None, *, omitted=None):
    from range48_batch import predictions as original
    from range48_external import fraction

    old = original(y, z, total, t, k, fold, omitted=omitted)
    bank = {}
    for suffix in ("", *("_" + s for s in (fold or {}))):
        for m in ("guard", "robust", "range", "natural"):
            bank[m + suffix] = old[m + suffix]
        base = old["robust" + suffix][0]
        p, mid, h = old["range" + suffix]
        bank["balanced" + suffix] = base + fraction(t, k) * (p - base), mid, h
    return bank


def replay(job):
    import range48_follow as study
    from natural48_mixture import evaluate

    return evaluate(job, study, partial(predictions, omitted=job[0]), track_refits=True)


def run(first, later, workers, draw=None, fast=True):
    import range48_follow as study
    from natural48_mixture import run_study

    run_study(
        first,
        later,
        workers,
        draw or partial(rare_draws, fast=fast),
        study,
        matched,
        replay,
        track_refits=True,
    )


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    from strata48_replay import prev

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, a, b = prev.authentimem(args.data)
    run(a, b, args.workers, fast=not args.portable)
