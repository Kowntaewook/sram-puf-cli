"""Replay predeclared assignments with both shallow and nested calibration fits."""

import argparse
from functools import partial
from pathlib import Path

import robust48_design as design
import robust48_follow as follow
from natural48_mixture import evaluate, run_study
from robust48_batch import predictions
from robust48_draw import matched, rare_draws
from strata48_replay import prev


def replay(job):
    name = job[0]
    # Route the omitted calibration table in the simulator. Full predictions never use this key.
    return evaluate(job, design, partial(predictions, omitted=name), track_refits=True)


def replay_followup(job):
    return evaluate(job, follow, partial(predictions, omitted=job[0], followup=True), track_refits=True)


def run(first, later, workers, draw=None, fast=True, followup=False):
    if followup:
        draw = draw or partial(follow.rare_draws, fast=fast)
        return run_study(
            first, later, workers, draw, follow, follow.matched, replay_followup, track_refits=True
        )
    if draw is None:
        draw = partial(rare_draws, fast=fast)
    run_study(first, later, workers, draw, design, matched, replay, track_refits=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--portable", action="store_true")
    parser.add_argument("--followup", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, first, later = prev.authentimem(args.data)
    run(first, later, args.workers, fast=not args.portable, followup=args.followup)
