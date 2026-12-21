"""Check CLI and replay invariants, earlier misses and the fixed precision stream."""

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
import blend48 as rule
import flex48 as survey
import radius48 as old

try:
    import numpy as np
except ImportError:
    np = None


def measured(sizes, seed, t, pilots):
    rows = rule.schedule(sizes, t, seed, pilots)
    for i, row in enumerate(rows):
        count = 6 if "pairs" in row else math.comb(len(row["positions"]), 2)
        group = row["group"]
        row["pairs_pct"] = (
            [pilots[i]] * 36
            if i < 3 and sum(sizes) >= 48
            else [
                2 + group * 0.25 + (row["board"] % 5) * (0.02 + group * 0.04) + v * 0.001
                for v in range(count)
            ]
        )
    return rows


class Current(unittest.TestCase):
    def test_schedule_and_inputs(self):
        for sizes in ([10], [1, 1, 1, 45], [17, 17, 17], [12, 7, 10, 22, 6], [154], [5] * 11):
            for t in rule.PREFIX:
                for p in ([1] * 3, [1, 1 + 5.5 * t, 1 + 11 * t], [1, 1, 12]):
                    rows = measured(sizes, 19, t, p)
                    a = old.estimate(sizes, t, 19, rows)
                    b = rule.estimate(sizes, t, 19, rows)
                    for k in ("status", "estimate_pct", "stop", "boards", "records"):
                        self.assertEqual(a[k], b[k])
                    self.assertEqual(b["radius48_width_pp"], a["width_pp"])
                    self.assertLessEqual(b["boards"], 48)
                    self.assertTrue(0 <= b["lower_pct"] <= b["estimate_pct"] <= b["upper_pct"] <= 100)
                    rows[-1]["board"] = 0
                    with self.assertRaises(ValueError):
                        rule.estimate(sizes, t, 19, rows)

    def test_width_components(self):
        self.assertEqual(rule.weights(51, 36, 36, 0.45, 0.5, 0), (1, 0, 0))
        self.assertEqual(rule.weights(51, 24, 36, 0.45, 0.5, 0)[0], 0)
        self.assertGreater(rule.weights(51, 36, 36, 0.45, 0.15, 0.1)[2], 0)
        self.assertAlmostEqual(rule.weights(51, 36, 36, 1, 0.15, 0.4)[1], 0.15)
        for sizes in ([154], [10], [20, 31], [1, 20, 30]):
            p = measured(sizes, 20, 0.2, [1, 1, 1])
            out = rule.estimate(sizes, 0.2, 20, p)
            ratio = 0.99 if sizes == [154] else rule.SMALL / old.SMALL if sizes == [10] else 1
            self.assertAlmostEqual(out["width_pp"], ratio * out["radius48_width_pp"])
            for row in p:
                row["pairs_pct"] = [0.125] * len(row["pairs_pct"])
            self.assertIsNone(rule.estimate(sizes, 0.2, 20, p)["width_pp"])

    def test_shape_location_scale_and_order(self):
        rows = measured([12, 7, 10, 22, 6], 3, 0.5, [1, 2, 3])
        a = rule.profile(rows, 5)
        for r in rows:
            r["pairs_pct"] = [v / 10 + 3 for v in r["pairs_pct"]]
            r["group"] = 4 - r["group"]
        b = rule.profile(rows[::-1], 5)
        for x, y in zip(a, b, strict=True):
            self.assertAlmostEqual(x, y)

    def test_standard_library_only(self):
        sizes = [18, 18, 18]
        rows = measured(sizes, 8, 0.3, [1, 1, 2])
        out = subprocess.check_output(
            [
                sys.executable,
                "-BS",
                str(ROOT / "src/blend48.py"),
                "--input",
                "-",
                "--sizes",
                "18",
                "18",
                "18",
                "--seed",
                "8",
                "--target",
                "0.3",
            ],
            input=json.dumps(rows).encode(),
        )
        self.assertEqual(json.loads(out), rule.estimate(sizes, 0.3, 8, rows))


@unittest.skipIf(np is None, "Array replay requires NumPy")
class Equivalence(unittest.TestCase):
    def compare(self, sizes, t, seed, rows):
        import blend48_design as design

        n, b = rule.PREFIX[t], len(rows)
        data = np.zeros((sum(sizes), 36))
        ids = np.array([[r["board"] - 1 for r in rows[:3]]])
        for row in rows[:3]:
            data[row["board"] - 1] = row["pairs_pct"]
        frame = design.Survey(data, sizes)
        groups = np.array([[r["group"] for r in rows[3:]]])
        left = np.array([sizes]) - np.bincount(frame.labels[ids[0]], minlength=len(sizes))
        q = np.array([survey.allocation(left[0].tolist(), b)])
        vals, noise = zip(*(survey.observe(row) for row in rows[3:]))
        stats, feature = frame.calculate(
            ids,
            groups,
            (left / np.maximum(q, 1))[0, groups],
            left,
            q,
            np.array([vals]),
            np.array([noise]),
            n,
            b,
        )
        live = rule.estimate(sizes, t, seed, rows)
        self.assertAlmostEqual(stats[0][0], live["estimate_pct"])
        self.assertAlmostEqual(2 * design.radii(frame, stats, feature, n, b)["blend48"][0], live["width_pp"])
        return live

    def test_batch_equivalence(self):
        for sizes in ([51], [12, 39], [1, 8, 42], [12, 7, 10, 22, 6]):
            for t in rule.PREFIX:
                for v in ([1, 1, 1], [1, 1 + 5.5 * t, 1 + 11 * t], [1, 1, 15]):
                    self.compare(sizes, t, 19, measured(sizes, 19, t, v))

    def test_constant_groups_tie(self):
        sizes = [17, 17, 17]
        values = [1.0, 1.0, 4.1]
        pilot = [values[row["group"]] for row in rule.schedule(sizes, 0.2, 8)]
        rows = rule.schedule(sizes, 0.2, 8, pilot)
        for row in rows:
            row["pairs_pct"] = [values[row["group"]]] * math.comb(len(row["positions"]), 2)
        self.assertIsNone(rule.profile(rows, 3))
        result = self.compare(sizes, 0.2, 8, rows)
        self.assertEqual(result["width_pp"], result["radius48_width_pp"])

    def test_inputs_lock(self):
        import blend48_batch as batch

        batch.verify()
        batch.source.verify()
        seeds = [
            batch.SEED + offset * 1000000 + i * 10000
            for s, offset in batch.baseline.OFFSETS.items()
            for i in range({"m3": 2, "mix66": 1}.get(s, 74))
        ]
        self.assertEqual(len(set(seeds)), 299)


class Tables(unittest.TestCase):
    def test_original_and_new_families(self):
        refs = {
            (r["panel"], r["source"], r["repeat"], r["scenario"], r["target"], r["group"], r["stop"]): r
            for r in old.read("cells")
            if r["method"] == "radius48"
        }
        pairs = defaultdict(list)
        labels = Counter()
        with (rule.OUT / "cells.csv").open() as file:
            for r in csv.DictReader(file):
                if r["method"] not in ("radius48", "blend48"):
                    continue
                key = tuple(
                    r[k] for k in ("panel", "source", "repeat", "scenario", "target", "group", "stop")
                )
                pairs[key].append(r)
                if r["repeat"] != "4" and r["method"] == "radius48":
                    self.assertEqual(refs.pop(key), r)
                if r["repeat"] == "4":
                    n = {"mix66": 1, "m3": 2}.get(r["source"], 74)
                    size = 23 if r["group"] != "natural" else (4 if r["target"] else 1)
                    self.assertEqual(int(r["family"]), n * size)
                if r["supported"] == "0":
                    self.assertEqual(
                        (r["status"], r["pilot_triples"], r["coverage_pct"]), ("unreachable", "0", "")
                    )
                    continue
                if r["repeat"] == "4" and r["group"] != "natural":
                    self.assertEqual(r["trials"], "40000")
                if r["method"] == "blend48":
                    labels[r["panel"]] += 1
                n, hits, family = map(int, (r["trials"], r["hits"], r["family"]))
                p = hits / n
                z = NormalDist().inv_cdf(1 - 0.05 / family)
                low = (p + z * z / (2 * n) - z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n)) / (
                    1 + z * z / n
                )
                self.assertAlmostEqual(100 * p, float(r["coverage_pct"]))
                self.assertAlmostEqual(100 * low, float(r["low_pct"]))
        self.assertFalse(refs)
        self.assertEqual(labels["check_extra"], 2 * 50 * (27 + 1))
        self.assertEqual(labels["check"], 2 * 24 * (27 + 1) + 8 + 8 + 8 + 5 + 4 + 4)
        for a, b in pairs.values():
            self.assertEqual((a["method"], b["method"]), ("radius48", "blend48"))
            for k in ("trials", "status", "bias_pp", "rmse_pp", "abs_bias_pp", "pilot_triples", "ordinary"):
                self.assertEqual(a[k], b[k])

    def test_cost(self):
        cost = defaultdict(set)
        for r in rule.read("cost"):
            self.assertLessEqual(int(r["peak"]), 48)
            self.assertEqual(r["trials"], "20000")
            if r["target"]:
                n = rule.PREFIX[float(r["target"])]
                self.assertAlmostEqual(float(r["records"]), 9 * n + 3 * (float(r["boards"]) - n))
            key = tuple(r[k] for k in ("source", "target", "scenario", "repeat", "panel"))
            cost[key].add(tuple(v for k, v in r.items() if k != "method"))
        self.assertEqual(len(cost), 2008 + 2 * 74 * 5 + 3 * 4)
        self.assertTrue(all(len(x) == 1 for x in cost.values()))

    def test_six_misses(self):
        misses = rule.read("misses")
        self.assertEqual(len(misses), 6)
        self.assertEqual(len({r["scenario"] for r in misses}), 5)
        self.assertEqual(sorted(int(r["shortfall"]) for r in misses), [1, 2, 3, 8, 12, 17])
        rows = rule.read("diagnosis")
        for r in misses:
            self.assertEqual(r["required"], "5764")
            self.assertLess(float(r["prior_low_pct"]), 95)
            self.assertGreaterEqual(float(r["blend_low_pct"]), 95)
            q = [x for x in rows if (x["scenario"], x["repeat"]) == (r["scenario"], r["repeat"])]
            self.assertEqual(sum(int(x["trials"]) for x in q), 6000)
            for k, l in (("hits", "misses"), ("blend_hits", "blend_misses")):
                self.assertEqual(int(r[k]), 6000 - sum(int(x[l]) for x in q))
        self.assertEqual(len(rule.read("neighbours")), 6)

    def test_new_assignments(self):
        matrices = rule.read("overall")
        for row in matrices:
            if row["method"] != "blend48" or row["stop"] != "all":
                continue
            self.assertEqual(row["pass95"], row["supported"])
            if row["repeat"] == "4":
                self.assertEqual(row["lower95"], row["supported"])
        for row in rule.read("changes"):
            if row["repeat"] == "4" and row["source"] in ("m3", "mix57", "mix66", "scum", "lpopi"):
                self.assertGreater(float(row["reduction_pct"]), 0)
                self.assertLess(float(row["excess_pp"]), float(row["old_excess_pp"]))
        self.assertEqual(sum(int(r["lower_missed"]) for r in rule.read("changes")), 4)

    def test_frame_variability(self):
        with (rule.OUT / "spread.csv").open() as file:
            rows = list(csv.DictReader(file))
        self.assertEqual(len(rows), 299)
        for r in rows:
            self.assertAlmostEqual(float(r["total_ss"]), float(r["within_ss"]) + float(r["between_ss"]))
            self.assertAlmostEqual(float(r["sd_pp"]) ** 2, float(r["total_ss"]) / (int(r["entries"]) - 1))


if __name__ == "__main__":
    unittest.main()
