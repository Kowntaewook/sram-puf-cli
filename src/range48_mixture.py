"""Replay on ordinary allocations and independently sampled rare stops."""

import argparse
from functools import partial
from pathlib import Path

import range48_design as design
from natural48_mixture import evaluate, run_study
from range48_batch import predictions
from strata48_replay import prev


def replay(job):
    return evaluate(job, design, partial(predictions, omitted=job[0]), track_refits=True)


def run(first, later, workers, draw=None, fast=True):
    if draw is None:
        draw = partial(design.rare_draws, fast=fast)
    run_study(first, later, workers, draw, design, design.matched, replay, track_refits=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--portable", action="store_true")
    args = parser.parse_args()
    prev.verify()
    _, a, b = prev.authentimem(args.data)
    run(a, b, args.workers, fast=not args.portable)
