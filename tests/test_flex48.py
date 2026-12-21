"""Live survey, frozen-input checks, matched controls and numerical edge cases."""

import json
import math
import subprocess
import sys
import unittest
from collections import Counter
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import flex48 as rule
import flex48_source as source

try:
    import numpy as np
except ImportError:
    np = None


class Live(unittest.TestCase):
    def test_random_frame_and_claims(self):
        for sizes in ([48], [1, 1, 2, 6, 40], [12, 7, 10, 22, 6], [1] * 75, [385, 400]):
            for target, n in rule.PREFIX.items():
                for pilot, stop in (
                    ([1, 1, 1], 24),
                    ([1, 1 + 5.5 * target, 1 + 11 * target], 36),
                    ([1, 1, 12], 48),
                ):
                    rows = rule.schedule(sizes, target, 975, pilot)
                    self.assertEqual(rows[:3], rule.schedule(sizes, target, 975))
                    self.assertEqual(len({r["board"] for r in rows}), len(rows))
                    self.assertEqual(len(rows), max(n, stop))
                    for i, r in enumerate(rows):
                        r["pairs_pct"] = (
                            [pilot[i]] * 36
                            if i < 3
                            else [
                                2 + 0.1 * i + 0.01 * j for j, _ in enumerate(combinations(r["positions"], 2))
                            ]
                        )
                    result = rule.estimate(sizes, target, 975, rows)
                    self.assertEqual(result["stop"], stop)
                    self.assertEqual(result["records"], 9 * n + 3 * (max(n, stop) - n))
                    self.assertTrue(result["upper_pct"] > result["lower_pct"])
                    rows[-1]["board"] = rows[0]["board"]
                    with self.assertRaises(ValueError):
                        rule.estimate(sizes, target, 975, rows)

    def test_live_constant_and_missing(self):
        for sizes in ([2], [10], [48], [51], [1, 23, 64]):
            rows = rule.schedule(sizes, 0.3, 42, [4.18] * 3)
            for r in rows:
                r["pairs_pct"] = [4.18] * (36 if "positions" in r else 6)
            self.assertEqual(rule.estimate(sizes, 0.3, 42, rows)["status"], "unresolved")
            rows[0]["pairs_pct"][0] = math.nan
            with self.assertRaises(ValueError):
                rule.estimate(sizes, 0.3, 42, rows)
        for sizes in ([0, 2], [], [-1, 51], [False, 51], [1]):
            with self.assertRaises(ValueError):
                rule.frame(sizes)

    def test_allocation_and_small_cost(self):
        self.assertEqual(rule.allocation([0, 1, 3, 45], 24), (0, 1, 2, 18))
        rows = rule.schedule([7], 0.2, 26)
        for row in rows:
            row["pairs_pct"] = list(range(6))
        r = rule.estimate([7], 0.2, 26, rows)
        self.assertEqual(r["records"], sum(len({v for pair in a["pairs"] for v in pair}) for a in rows))
        self.assertAlmostEqual(r["se_pp"], math.sqrt(3.5 / 42))
        self.assertAlmostEqual(r["estimate_pct"], 2.5)
        self.assertEqual(r["boards"], 7)

    def test_standalone_schedule(self):
        output = subprocess.check_output(
            [
                sys.executable,
                "-BS",
                str(ROOT / "src/flex48.py"),
                "--sizes",
                "75",
                "--seed",
                "15",
                "--target",
                "0.3",
                "--schedule",
            ]
        )
        self.assertEqual(json.loads(output), rule.schedule([75], 0.3, 15))

    def test_reader_rejects_unknown_records(self):
        with self.assertRaises(ValueError):
            source.scum(bytes(source.CHUNK * 20))
        with self.assertRaises(ValueError):
            source.esp(b"REGION")
        self.assertEqual(len(source.manifest()), 130)


class Results(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = rule.read("cells")

    def test_coverage_and_support(self):
        expected = {"legacy51": (288, 264), "mix57": (288, 264), "mix66": (5, 4), "m3": (8, 8)}
        for r in rule.read("overall"):
            if r["stop"] != "all" or r["method"] != "flex48":
                continue
            if r["group"] != "natural":
                self.assertEqual(int(r["supported"]), expected[r["source"]][int(r["group"] == "paid")])
            self.assertEqual(r["pass95"], r["supported"])
            self.assertEqual(r["lower95"], r["supported"])
        for r in self.rows:
            if r["supported"] == "0":
                self.assertEqual(r["status"], "unreachable")
                self.assertEqual(r["pilot_triples"], "0")
                self.assertEqual(r["coverage_pct"], "")
            else:
                self.assertAlmostEqual(float(r["coverage_pct"]), 100 * int(r["hits"]) / int(r["trials"]))
                self.assertLessEqual(float(r["low_pct"]), float(r["coverage_pct"]))

    def test_failure_and_recovery(self):
        bank = {r["method"]: r for r in rule.read("diagnosis") if r["repeat"] == "1"}
        for method, hits in [("narrow", 3571), ("grouped", 4881), ("flex48", 5917)]:
            self.assertEqual(int(bank[method]["hits"]), hits)
            self.assertEqual(int(bank[method]["trials"]), 6000)
            self.assertEqual(bank[method]["rmse_pp"], bank["flex48"]["rmse_pp"])

    def test_point_invariance(self):
        keys = ("source", "repeat", "scenario", "target", "group", "stop")
        bank = {}
        for row in self.rows:
            if row["method"] == "pooled":
                continue
            k = tuple(row[f] for f in keys)
            point = tuple(row[f] for f in ("bias_pp", "rmse_pp", "trials", "ordinary", "family"))
            self.assertEqual(bank.setdefault(k, point), point)
        all_rows = rule.read("overall")
        for frame in ("legacy51", "mix57"):
            for repeat in ("0", "1"):
                scores = {
                    r["method"]: r
                    for r in all_rows
                    if r["source"] == frame
                    and r["repeat"] == repeat
                    and r["stop"] == "all"
                    and r["group"] == "paid"
                }
                self.assertLess(float(scores["flex48"]["rmse_pp"]), float(scores["pooled"]["rmse_pp"]))
                self.assertGreater(float(scores["flex48"]["width_pp"]), float(scores["narrow"]["width_pp"]))

    def test_billing_and_no_enlargement(self):
        bank = {}
        for r in rule.read("cost"):
            self.assertLessEqual(int(r["peak"]), 48)
            key = tuple(r[k] for k in ("source", "scenario", "target", "repeat"))
            self.assertEqual(bank.setdefault(key, r["records"]), r["records"])
            if r["target"]:
                n = rule.PREFIX[float(r["target"])]
                self.assertAlmostEqual(float(r["records"]), 9 * n + 3 * (float(r["boards"]) - n))
                self.assertEqual(sum(int(r["stop" + str(i)]) for i in (24, 36, 48)), 20000)
            else:
                self.assertEqual(int(r["peak"]), {"scum": 10, "lpopi": 6}[r["source"]])
        self.assertEqual(Counter(r["source"] for r in rule.read("audit")), {"scum": 10, "lpopi": 6})


@unittest.skipIf(np is None, "Vector replay needs NumPy")
class Batch(unittest.TestCase):
    def test_numeric_and_lock(self):
        import flex48_design as d

        source.verify()
        self.assertTrue((d.small(np.full((3, 6, 6), 0.1))[1] == 0).all())
        for sizes in [(51,), (1, 2, 48)]:
            f = d.Survey(np.full((51, 36), 4.18), sizes)
            for b in (24, 36, 48):
                data, _ = f.draw(np.arange(5), 24, b, np.random.default_rng(34), True)
                self.assertTrue((d.intervals(data, 24, b)["flex48"] == 0).all())

    def test_live_vector_same_samples(self):
        import flex48_design as d

        for sizes in ([1, 1, 2, 53], [48], [16, 38, 8]):
            n = sum(sizes)
            f = d.Survey(np.random.default_rng(2).uniform(1, 7, size=(n, 36)), sizes)
            for t in rule.PREFIX:
                for seed in range(4):
                    pilots = rule.schedule(sizes, t, seed)
                    ids = [r["board"] - 1 for r in pilots]
                    survey = rule.schedule(sizes, t, seed, f.y[ids].tolist())
                    for row in survey:
                        i = row["board"] - 1
                        row["pairs_pct"] = [
                            float(f.p[i, rule.PAIRS.index((a - 1, b - 1))])
                            for a, b in combinations(row["positions"], 2)
                        ]
                    r = rule.estimate(sizes, t, seed, survey)
                    rest = survey[3:]
                    m = rule.PREFIX[t]
                    b = len(survey)
                    ix = np.flatnonzero((f.pilots == sorted(ids)).all(1))
                    left, q = [v[ix] for v in f.layout(b)]
                    labels = np.array([[x["group"] for x in rest]])
                    w = (left / np.maximum(q, 1))[0, labels]
                    picks = np.array([x["board"] - 1 for x in rest])
                    cols = [rule.TRIPLES.index(tuple(i - 1 for i in x["positions"])) for x in survey[m:]]
                    values = f.y[picks]
                    noise = f.full_var[picks]
                    if cols:
                        values[m - 3 :] = f.x[picks[m - 3 :], cols]
                        noise[m - 3 :] = f.short_var[picks[m - 3 :], cols]
                    stats = f.calculate(
                        np.array([ids]), labels, w, left, q, values[None, :], noise[None, :], m, b
                    )
                    h = d.intervals(stats, m, b)["flex48"][0]
                    self.assertAlmostEqual(stats[0][0], r["estimate_pct"])
                    self.assertAlmostEqual(min(100.0, stats[0][0] + h), r["upper_pct"])
                    self.assertAlmostEqual(max(0.0, stats[0][0] - h), r["lower_pct"])


if __name__ == "__main__":
    unittest.main()
