"""Plan fixed ordinal partitions and counts from four development dispersions."""

from math import ceil

import numpy as np

import block48 as live
from boot import TRIPLE_PAIRS
from quota48_design import CONFIGS


def partitions(g, mode):
    yield "whole"
    if live.old.SIZES[g] != 15 or (mode == "no_cy4" and live.old.STRATA[g] == "CY4"):
        return
    if mode == "cut":
        yield "range_10"
        return
    for i in range(2, 14):
        yield f"range_{i}"
        for j in range(i + 2, 14):
            yield f"range_{i}_{j}"
        if i <= 11:
            yield f"last_{i}"
        if i >= 4:
            yield f"first_{i}"


def costs(frames):
    if frames.shape != (4, 345, 36):
        raise ValueError("Use exactly the four development windows.")
    y = frames.mean(2)
    w = frames[:, :, TRIPLE_PAIRS].mean(3).var(2)
    memo = {}

    def get(ids):
        if ids not in memo:
            size = len(ids)
            between = y[:, ids].var(1, ddof=1)
            within = w[:, ids].mean(1)
            memo[ids] = [
                (q - c, c, size**2 * ((1 / q - 1 / size) * between + c * within / q**2))
                for q in range(1, min(size, 12) + 1)
                for c in range(q + 1)
            ]
        return memo[ids]

    return get


def options(g, mode, get):
    best = {}
    for rule in partitions(g, mode):
        states = {(0, 0): (0.0, np.zeros(4), ())}
        for ids in live.groups(g, rule):
            nxt = {}
            for f, c, v in get(ids):
                cost = v.sum()
                for (a, b), (loss, s, ls) in states.items():
                    if a + b + f + c > 12:
                        continue
                    key = (a + f, b + c)
                    if key not in nxt or loss + cost < nxt[key][0]:
                        nxt[key] = (loss + cost, s + v, ls + ((f, c),))
            states = nxt
        for key, (loss, v, counts) in states.items():
            if key not in best or loss < best[key][0]:
                best[key] = (loss, v, (rule, counts))
    return best


def combine(choices):
    states = {(0, 0): (0.0, np.zeros(4), ())}
    for opts in choices:
        nxt = {}
        for (a, b), (u, v, seq) in states.items():
            for (f, c), (loss, s, plan) in opts.items():
                key = (a + f, b + c)
                if sum(key) > 45 or key[0] > 33 or key[1] > 24:
                    continue
                if key not in nxt or u + loss < nxt[key][0]:
                    nxt[key] = (u + loss, v + s, seq + (plan,))
        states = nxt
    return states


def plans(frames):
    get = costs(frames)
    main = [options(g, "block48", get) for g in range(15)]
    for mode in ("block48", "cut", "no_cy4"):
        choices = [
            options(g, mode, get)
            if mode == "cut" or (mode == "no_cy4" and live.old.STRATA[g] == "CY4")
            else main[g]
            for g in range(15)
        ]
        states = combine(choices)
        for n, b in CONFIGS:
            _, v, allocation = states[n - 3, b - n]
            cap = live.old.allocation("quota48", n, b)[1]
            radius = min(cap, ceil(2.4 * 100 * np.sqrt(v.max()) / 345) / 100)
            row = {"method": mode, "reserved": n, "paid": b, "radius_pp": radius}
            for g, (rule, counts) in enumerate(allocation):
                row[f"split{g}"] = rule
                row[f"counts{g}"] = "|".join(f"{a}/{c}" for a, c in counts)
            yield row


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    import lean48_design
    from order48_study import prev

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--auth", type=Path, required=True)
    data = lean48_design.windows.prior.panels(parser.parse_args().auth)
    prev.write("plans", list(plans(data[:4])), folder=live.OUT)
