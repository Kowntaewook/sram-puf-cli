"""Check interval nesting, numerical equivalence and matched validation."""

import csv
import json
import math
import subprocess
import sys
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from statistics import NormalDist

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import flex48 as old
import radius48 as rule

try:
    import numpy as np
except ImportError:
    np = None


def measured(sizes, seed, pilot, t):
    rows = rule.schedule(sizes, t, seed, pilot)
    for i, r in enumerate(rows):
        if "pairs" in r:
            r["pairs_pct"] = [i + v / 5 for v in range(6)]
        elif i < 3:
            r["pairs_pct"] = [pilot[i]] * 36
        else:
            r["pairs_pct"] = [
                (r["board"] % 7) + v / 30 + r["group"] / 5 for v in range(math.comb(len(r["positions"]), 2))
            ]
    return rows


class Live(unittest.TestCase):
    def test_limits(self):
        for ratio, expected in [(0, 1.0), (0.5, 1.0), (0.625, 0.5), (0.75, 0.0), (2, 0.0)]:
            self.assertAlmostEqual(rule.gap_weight(ratio, 1.0), expected)
        self.assertEqual(rule.gap_weight(0.0, 0.0), 1.0)
        for N in (48, 51, 66, 154, 345, 1000):
            for n in old.PREFIX.values():
                for k in (24, 36, 48):
                    b = max(n, k)
                    for g in (0, 0.25, 0.5, 1):
                        self.assertLessEqual(rule.multiplier(N, n, b, g), old.multiplier(n, b) + 1e-14)
                        self.assertGreaterEqual(rule.multiplier(N, n, b, g), 1.96)

    def test_schedule_invariant(self):
        for sizes in ([8], [7, 3], [1, 1, 1, 45], [14, 8, 20, 10, 5], [1] * 51, [154]):
            for t in old.PREFIX:
                for v in ([1, 1, 1], [1, 1 + 5.5 * t, 1 + 11 * t], [1, 1, 9]):
                    rows = measured(sizes, 29, v, t)
                    a = rule.estimate(sizes, t, 29, rows)
                    b = old.estimate(sizes, t, 29, rows)
                    for key in ("estimate_pct", "se_pp", "boards", "records", "stop", "status"):
                        self.assertEqual(a[key], b[key])
                    self.assertEqual(a["flex_width_pp"], b["width_pp"])
                    self.assertGreaterEqual(a["lower_pct"], b["lower_pct"] - 1e-12)
                    self.assertLessEqual(a["upper_pct"], b["upper_pct"] + 1e-12)
                    rows[0]["board"] = 0
                    with self.assertRaises(ValueError):
                        rule.estimate(sizes, t, 29, rows)

    def test_zero_and_clipping(self):
        for sizes in ([5], [50]):
            rows = measured(sizes, 3, [1, 1, 1], 0.3)
            for r in rows:
                r["pairs_pct"] = [0.1] * len(r["pairs_pct"])
            result = rule.estimate(sizes, 0.3, 3, rows)
            self.assertEqual(result["status"], "unresolved")
            self.assertIsNone(result["width_pp"])
            rows[-1]["pairs_pct"][0] = 99
            result = rule.estimate(sizes, 0.3, 3, rows)
            self.assertGreaterEqual(result["lower_pct"], 0)
            self.assertLessEqual(result["width_pp"], result["flex_width_pp"])

    def test_json(self):
        rows = measured([4, 6, 50], 123, [2.0, 3.0, 5.0], 0.3)
        result = json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    "-BS",
                    str(ROOT / "src/radius48.py"),
                    "--input",
                    "-",
                    "--sizes",
                    "4",
                    "6",
                    "50",
                    "--target",
                    "0.3",
                    "--seed",
                    "123",
                ],
                input=json.dumps(rows).encode(),
            )
        )
        self.assertEqual(result, rule.estimate([4, 6, 50], 0.3, 123, rows))


@unittest.skipIf(np is None, "NumPy needed to regenerate the tables")
class Vector(unittest.TestCase):
    def test_lock_and_windows(self):
        import radius48_source as src

        src.verify()
        windows = src.further()
        self.assertEqual(len(set(windows)), 50)
        self.assertFalse(set(windows) & set(src.prev.WINDOWS))
        pairs = np.arange(400).reshape(20, 20)
        frame = np.array([[pairs[w[a], w[b]] for a, b in old.PAIRS] for w in src.prev.WINDOWS])[:, None, :]
        result = src.combine(frame, windows)
        for w, r in zip(windows, result[:, 0], strict=True):
            np.testing.assert_array_equal(r, [pairs[w[a], w[b]] for a, b in old.PAIRS])
        frame[0, 0, 0] += 1
        with self.assertRaises(ValueError):
            src.combine(frame, windows)

    def test_paired_vs_live(self):
        from unittest.mock import Mock

        import radius48_batch as batch

        for sizes in ([1, 1, 46], [51], [12, 7, 10, 22, 6]):
            for t in (0.2, 0.4):
                for pilot in ([1.0, 1.0, 1.0], [1.0, 1 + 5.5 * t, 1 + 11 * t], [1.0, 1.0, 11.0]):
                    rows = measured(sizes, 11, pilot, t)
                    N = sum(sizes)
                    live = rule.estimate(sizes, t, 11, rows)
                    q = old.frame(sizes)
                    b = len(rows)
                    n = old.PREFIX[t]
                    s = batch.design.Survey(np.zeros((N, 36)), q)
                    ids = np.array([[r["board"] - 1 for r in rows[:3]]])
                    s.y[ids[0]] = pilot
                    groups = np.array([[r["group"] for r in rows[3:]]])
                    left = np.array([[m - sum(r["group"] == j for r in rows[:3]) for j, m in enumerate(q)]])
                    quota = np.array([old.allocation(left[0].tolist(), b)])
                    values, noise = zip(*(old.observe(r) for r in rows[3:]))
                    stats = s.calculate(
                        ids,
                        groups,
                        (left / np.maximum(quota, 1))[0, groups],
                        left,
                        quota,
                        np.array([values]),
                        np.array([noise]),
                        n,
                        b,
                    )
                    s.draw = Mock(return_value=(stats, None))
                    result = batch.paired(s, None, n, b, None)["radius48"]
                    np.testing.assert_allclose(
                        [x[0] for x in result],
                        [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                        atol=1e-12,
                        rtol=0,
                    )

    def test_invalid_counts_as_miss(self):
        import radius48_batch as batch

        run = batch.prev.Replay(0, 0)
        for m in ("flex48", "radius48"):
            run.score("scum", m, 1.0, (np.ones(12),) * 3)
        rows = list(batch.summaries(run.cells, ("method",)))
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(r["width_pp"] == "" and r["coverage_pct"] == 0 for r in rows))


class Published(unittest.TestCase):
    def test_matched_streams(self):
        prior = {
            (r["source"], r["scenario"], r["repeat"], r["target"], r["group"], r["stop"]): r
            for r in old.read("cells")
            if r["method"] == "flex48"
        }
        trials = defaultdict(list)
        with (rule.OUT / "cells.csv").open() as f:
            for r in csv.DictReader(f):
                key = tuple(r[k] for k in ("source", "scenario", "repeat", "target", "group", "stop"))
                if r["panel"] == "replay" and r["method"] == "flex48":
                    ref = prior.pop(key)
                    self.assertEqual(ref, {k: r[k] for k in ref})
                if r["method"] in ("radius48", "flex48"):
                    trials[(r["panel"], *key)].append(r)
                if r["supported"] == "0":
                    self.assertEqual(r["pilot_triples"], "0")
                    self.assertEqual(r["coverage_pct"], "")
                    continue
                hits, n, family = map(int, (r["hits"], r["trials"], r["family"]))
                z = NormalDist().inv_cdf(1 - 0.05 / family)
                p = hits / n
                low = (p + z * z / (2 * n) - z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n)) / (
                    1 + z * z / n
                )
                self.assertAlmostEqual(100 * p, float(r["coverage_pct"]))
                self.assertAlmostEqual(100 * low, float(r["low_pct"]))
        self.assertFalse(prior)
        for a, b in trials.values():
            self.assertEqual((a["method"], b["method"]), ("flex48", "radius48"))
            for k in ("status", "ordinary", "trials", "rmse_pp", "abs_bias_pp", "bias_pp"):
                self.assertEqual(a[k], b[k])
            if b["supported"] == "1":
                self.assertLessEqual(int(b["hits"]), int(a["hits"]))
                self.assertLessEqual(float(b["width_pp"]), float(a["width_pp"]) + 1e-12)

    def test_cost_and_decomposition(self):
        for r in rule.read("decomposition"):
            self.assertAlmostEqual(
                sum(float(r[k]) for k in ("scale_pp", "multiplier_pp", "pool_pp")), float(r["total_pp"])
            )
        costs = defaultdict(set)
        for r in rule.read("cost"):
            self.assertLessEqual(int(r["peak"]), 48)
            key = tuple(r[k] for k in ("panel", "scenario", "repeat", "target", "source"))
            costs[key].add((r["records"], r["boards"]))
            self.assertEqual(r["trials"], "20000")
        self.assertTrue(all(len(x) == 1 for x in costs.values()))

    def test_precision_and_initial_misses(self):
        fields = ("scenario", "target", "group", "stop")
        initial = Counter()
        misses = []
        with (rule.OUT / "cells.csv").open() as f:
            for row in csv.DictReader(f):
                if (row["panel"], row["source"], row["method"]) != ("new_windows", "legacy51", "radius48"):
                    continue
                if row["group"] == "natural":
                    continue
                key = tuple(row[k] for k in fields)
                initial[key] += 1
                if float(row["low_pct"]) < 95:
                    misses.append(key)
        self.assertEqual((len(initial), set(initial.values())), (1150, {2}))
        self.assertEqual((len(misses), len(set(misses))), (6, 5))
        self.assertEqual({key[1] for key in misses}, {"0.2"})
        z = NormalDist().inv_cdf(1 - 0.05 / 1150)
        with (rule.OUT / "precision.csv").open() as f:
            for row in csv.DictReader(f):
                self.assertEqual(initial.pop(tuple(row[k] for k in fields)), 2)
                self.assertEqual((row["source"], row["family"], row["invalid"]), ("legacy51", "1150", "0"))
                n = int(row["trials"])
                self.assertEqual(n, 40000)
                p = int(row["hits"]) / n
                low = (p + z * z / (2 * n) - z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n)) / (
                    1 + z * z / n
                )
                self.assertAlmostEqual(float(row["coverage_pct"]), 100 * p)
                self.assertAlmostEqual(float(row["low_pct"]), 100 * low)
                self.assertGreaterEqual(low, 0.95)
        self.assertFalse(initial)

    def test_full_grids(self):
        self.assertEqual(len(rule.read("windows")), 50)
        self.assertEqual(
            Counter(
                r["panel"]
                for r in rule.read("overall")
                if r["method"] == "radius48" and r["group"] == "stops" and r["stop"] == "all"
            ),
            {"replay": 8, "fresh": 8, "new_windows": 4},
        )
        for r in rule.read("overall"):
            if r["method"] != "radius48" or r["stop"] != "all" or r["source"] not in ("legacy51", "mix57"):
                continue
            windows = 50 if r["panel"] == "new_windows" else 24
            expected = windows * {"stops": 12, "paid": 11, "natural": 4}[r["group"]]
            self.assertEqual(int(r["supported"]), expected)
            self.assertEqual(int(r["pass95"]), expected)


if __name__ == "__main__":
    unittest.main()
