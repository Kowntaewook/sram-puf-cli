"""Compare the live and vector estimators on matched schedules from the measured frames."""

import argparse
from collections import Counter

import numpy as np

import equal48 as rule
import equal48_batch as batch
import equal48_design as design
import flex48 as flex


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true")
    args = parser.parse_args()
    batch.verify()
    seen = Counter()
    worst = 0.0
    jobs, _ = batch.base.source.work(args.cache, 3)
    for s, i, p, sizes, _count, add in jobs:
        if s not in ("legacy51", "mix57") or i not in (0, 6, 12, 22, 36, 49):
            continue
        f = design.Survey(p, sizes)
        for t, n in rule.PREFIX.items():
            for seed in range(1, 55):
                pilot = rule.schedule(sizes, t, seed)
                y = [float(f.y[r["board"] - 1]) for r in pilot]
                if flex.decide(y, t) != 48:
                    continue
                rows = rule.schedule(sizes, t, seed, y)
                idx = np.array([[r["board"] - 1 for r in rows]])
                full = idx[:, :n]
                picks = idx[:, 3:]
                col = np.array(
                    [[flex.TRIPLES.index(tuple(k - 1 for k in row["positions"])) for row in rows[n:]]]
                )
                for j, r in enumerate(rows):
                    r["pairs_pct"] = (
                        p[idx[0, j]] if j < n else p[idx[0, j], list(flex.INDEX[col[0, j - n]])]
                    ).tolist()
                live = rule.estimate(sizes, t, seed, rows)
                compact = rule.estimate(sizes, t, seed, rows, mode="compact")
                pilots = full[:, :3]
                groups = f.labels[picks]
                left = np.array([sizes]) - np.bincount(f.labels[pilots[0]], minlength=len(sizes))
                q = np.array([flex.allocation(left[0].tolist(), 48)])
                scores, noise = zip(*(flex.observe(row) for row in rows[3:]))
                obs = f.calculate(
                    pilots,
                    groups,
                    (left / np.maximum(q, 1))[0, groups],
                    left,
                    q,
                    np.array([scores]),
                    np.array([noise]),
                    n,
                    48,
                )
                bank, info = design.predict(f, obs, full, picks, col, n, 48, True)
                delta = max(
                    abs(x - result[k])
                    for name, result in (("equal48", live), ("compact", compact))
                    for x, k in zip(bank[name][:, 0], ["estimate_pct", "lower_pct", "upper_pct"], strict=True)
                )
                if (
                    delta > 1e-11
                    or bool(info[1][0]) != live["upper_alert"]
                    or bool(info[3][0]) != live["upper_buffer"]
                    or not live["adjusted_margins"]
                ):
                    raise AssertionError((s, i, add, t, seed, delta))
                worst = max(delta, worst)
                seen[
                    s, "alarm" if live["upper_alert"] else "quiet" if live["upper_buffer"] else "unprotected"
                ] += 1
                # Use every 48-board stop for the first eight seeds, then the next such stop.
                if seed >= 9:
                    break
    if sum(seen.values()) != 316 or not all(seen["mix57", k] for k in ("unprotected", "quiet", "alarm")):
        raise AssertionError("Expected all three risk bands across the selected schedules")
    print("Live measured schedules", sum(seen.values()), "max absolute difference", worst, seen)


if __name__ == "__main__":
    main()
