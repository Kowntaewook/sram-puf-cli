"""Current-only sampling, exhaustion, estimator and replay checks."""

import json
import math
import shutil
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from itertools import product
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import block48 as rule

try:
    import numpy as np
except ImportError:
    np = None


def pilots(t, k):
    return {24: [1.0, 1.0, 1.0], 36: [0.0, 0.0, t * math.sqrt(90)], 48: [0.0, 0.0, 10.0]}[k]


def inputs(m, t, k, seed=41):
    p = pilots(t, k)
    rows, _ = rule.assignments(seed, t, m, p)
    for i, r in enumerate(rows):
        r["score_pct"] = p[i] if i < 3 else r["board"] / 10
    return rows


class Live(unittest.TestCase):
    def test_all_decisions_and_weights(self):
        self.assertEqual(rule.NUMBER[:15], (1, 10, 11, 12, 13, 14, 15, 2, 3, 4, 5, 6, 7, 8, 9))
        for mode, t, k in product(rule.MODES, rule.old.PREFIX, (24, 36, 48)):
            with self.subTest(mode=mode, t=t, k=k):
                rows = inputs(mode, t, k)
                v = rule.calculate(rows, 41, t, mode)
                ref = rule.old.schedule(41, t, "quota48", pilots(t, k))
                n = rule.old.PREFIX[t]
                self.assertEqual(len({r["board"] for r in rows}), len(ref))
                self.assertEqual(v["records"], sum(len(r["positions"]) for r in ref))
                self.assertEqual(v["reference_records"], 0)
                self.assertEqual(v["stop"], k)
                self.assertEqual(v["union_boards"], max(n, k))
                self.assertLessEqual(v["union_boards"], 48)
                self.assertEqual([r["board"] for r in rows[:3]], [r["board"] for r in ref[:3]])
                for i, r in enumerate(rows):
                    self.assertEqual(len(set(r["positions"])), 9 if i < n else 3)
                    self.assertTrue(set(r["positions"]) <= set(range(1, 10)))
                spec, h = rule.allocation(mode, n, max(n, k))
                self.assertLessEqual(h, rule.old.allocation("quota48", n, max(n, k))[1])
                total = sum(pilots(t, k))
                initial = {r["board"] - 1 for r in rows[:3]}
                sampled = {r["board"] - 1: r["score_pct"] for r in rows[3:]}
                for g, (label, _) in enumerate(spec):
                    for block in rule.groups(g, label):
                        pool = set(block) - initial
                        if pool:
                            total += len(pool) * fmean(sampled[j] for j in pool if j in sampled)
                self.assertAlmostEqual(total / 345, v["verification_pct"])
                if mode == "quota48":
                    self.assertAlmostEqual(
                        rule.old.calculate(rows, 41, t, mode)["verification_pct"], total / 345
                    )

    def test_exhaustion(self):
        for t in rule.old.PREFIX:
            # Chip12 and Chip14 occupy the entire even suffix of CY4.
            ids = [93, 95, 92]
            for k in (24, 36, 48):
                _, b, n, _, blocks = rule.design(ids, pilots(t, k), t, "block48")
                self.assertEqual(sum(len(ss) for ss, _, _ in blocks), 342)
                self.assertEqual(sum(a for _, a, _ in blocks), n - 3)
                self.assertEqual(sum(c for _, _, c in blocks), b - n)
                self.assertTrue(all(1 <= a + c <= len(ss) for ss, a, c in blocks))
                self.assertEqual(set(range(345)) - set(ids), {j for ss, _, _ in blocks for j in ss})

    def test_tamper(self):
        for altered in (
            {"board": True},
            {"positions": [2, 3, 4]},
            {"stratum": "other"},
            {"score_pct": float("nan")},
            {"score_pct": True},
            {"past_mean": 4.0},
        ):
            data = inputs("block48", 0.3, 48)
            data[5].update(altered)
            with self.assertRaises(ValueError):
                rule.calculate(data, 41, 0.3, "block48")
        rows = inputs("block48", 0.3, 48)
        for invalid in (rows[:-1], rows + rows[:1], rows[::-1]):
            with self.assertRaises(ValueError):
                rule.calculate(invalid, 41, 0.3, "block48")
        with self.assertRaises(ValueError):
            rule.calculate(rows, 41, 0.3, "quota48")

    def test_live_only_two_plan_files(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "src").mkdir()
            for m in ("block48", "quota48"):
                dest = root / "results" / m
                dest.mkdir(parents=True)
                shutil.copyfile(ROOT / "src" / f"{m}.py", root / "src" / f"{m}.py")
                shutil.copyfile(ROOT / "results" / m / "plans.csv", dest / "plans.csv")
            cmd = [
                sys.executable,
                "-BS",
                str(root / "src" / "block48.py"),
                "--seed",
                "41",
                "--target-rmse",
                ".3",
            ]
            for m, args in (("quota48", []), ("block48", ["--method", "block48"])):
                rows = inputs(m, 0.3, 48)
                scheduled = json.loads(
                    subprocess.check_output([*cmd, *args, "--schedule", "--pilot", "0", "0", "10"])
                )
                self.assertEqual(scheduled, [{k: v for k, v in r.items() if k != "score_pct"} for r in rows])
                actual = json.loads(
                    subprocess.check_output([*cmd, *args, "--input", "-"], input=json.dumps(rows).encode())
                )
                self.assertEqual(actual, [rule.calculate(rows, 41, 0.3, m)])

    def test_json_reports(self):
        for v in rule.VIEWS:
            data = subprocess.check_output(
                [sys.executable, "-BS", rule.__file__, "--format", "json", "--view", v]
            )
            self.assertEqual(len(json.loads(data)), len(rule.read(v)))


class Reports(unittest.TestCase):
    def test_budget(self):
        reference = {(r["scenario"], r["target"]): r for r in rule.old.read("cost") if r["design"] == "pilot"}
        bills = rule.read("cost")
        self.assertEqual(len(bills), 192)
        for r in bills:
            n = rule.old.PREFIX[float(r["target"])]
            b = sum(k * int(r[f"paid{k}"]) for k in (24, 30, 36, 48)) / 20000
            self.assertAlmostEqual(b, float(r["boards"]))
            self.assertAlmostEqual(9 * n + 3 * (b - n), float(r["records"]))
            self.assertLessEqual(int(r["peak"]), 48)
            if r["repeat"] == "0":
                old = reference[r["scenario"], r["target"]]
                for key in ("boards", "records", "stop24", "stop36", "stop48"):
                    self.assertAlmostEqual(float(r[key]), float(old[key]))

    def test_two_runs_by_paid_and_nominal_size(self):
        for view, size in (("cells", 288), ("paid", 264)):
            data = rule.read(view)
            for repeat in ("0", "1"):
                rows = [
                    r
                    for r in data
                    if r["method"] == "block48" and r["repeat"] == repeat and r["stop"] != "all"
                ]
                self.assertEqual(len({(r["scenario"], r["target"], r["stop"]) for r in rows}), size)
                for r in rows:
                    self.assertGreaterEqual(int(r["trials"]), 3000)
                    self.assertAlmostEqual(100 * int(r["hits"]) / int(r["trials"]), float(r["coverage_pct"]))
                    self.assertGreaterEqual(float(r["coverage_pct"]), float(r["low_pct"]))
                    self.assertGreaterEqual(float(r["low_pct"]), 95.0)
                if view == "paid":
                    self.assertEqual(Counter(int(r["stop"]) for r in rows), {24: 48, 30: 24, 36: 96, 48: 96})
                    self.assertTrue(
                        all(
                            int(r["trials"]) == 6000
                            for r in rows
                            if r["target"] == "0.2" and r["stop"] == "36"
                        )
                    )

    def test_original_metrics_and_order_dependence(self):
        for repeat in ("0", "1"):
            results = {
                r["method"]: r
                for r in rule.read("summary")
                if r["phase"] == "raw" and r["repeat"] == repeat and r["group"] == "stops"
            }
            self.assertEqual(int(results["block48"]["cells"]), 240)
            for k in ("abs_bias_pp", "rmse_pp", "width_pp"):
                self.assertLess(float(results["block48"][k]), float(results["quota48"][k]))
            if repeat == "0":
                ratio = float(results["archived"]["rmse_pp"]) / float(results["lean48"]["rmse_pp"])
                self.assertAlmostEqual(100 * (ratio - 1), 43.02, places=2)
            rows = [
                r
                for r in rule.read("precision")
                if r["phase"] == "raw" and r["repeat"] == repeat and r["group"] == "stops"
            ]
            self.assertEqual(len(rows), 240)
            self.assertTrue(all(float(r["mse_upper"]) < 0 for r in rows))
            for tag in ("new", "old"):
                self.assertLess(
                    abs(fmean(float(r[tag + "_predicted_pp"]) - float(r[tag + "_rmse_pp"]) for r in rows)),
                    0.0005,
                )
        stress = [r for r in rule.read("stress") if r["group"] == "paid"]
        self.assertEqual(len(stress), 352)
        self.assertTrue(all((float(r["coverage_pct"]) >= 95) == (r["method"] == "quota48") for r in stress))


@unittest.skipIf(np is None, "Batch verification requires NumPy")
class Batch(unittest.TestCase):
    def test_live_and_batch_on_same_pilots(self):
        import block48_batch as batch
        import boot

        rng = np.random.default_rng(121)
        p = rng.uniform(0, 10, (345, 36))
        x = p[:, boot.TRIPLE_PAIRS].mean(2)
        y = p.mean(1)
        for mode, t, k in product(rule.MODES, rule.old.PREFIX, (24, 36, 48)):
            rows = inputs(mode, t, k)
            ids = [r["board"] - 1 for r in rows[:3]]
            full = y.copy()
            full[ids] = pilots(t, k)
            keys = np.ones((1, 345)) * 0.99
            triples = np.zeros((1, 345), dtype=np.uint8)
            for seq, r in enumerate(rows[3:]):
                j = r["board"] - 1
                keys[0, j] = seq / 100
                if len(r["positions"]) == 3:
                    v = tuple(i - 1 for i in r["positions"])
                    triples[0, j] = boot.TRIPLES.index(v)
                    r["score_pct"] = float(x[j, triples[0, j]])
                else:
                    r["score_pct"] = float(full[j])

            class Draws:
                def random(self, shape, values=keys):
                    return values.copy()

                def integers(self, *args, values=triples, **kwargs):
                    return values.copy()

            observed = batch.draw(full, x, x.var(1), np.array([ids]), t, k, Draws(), [mode])[mode][0]
            self.assertAlmostEqual(observed[0], rule.calculate(rows, 41, t, mode)["verification_pct"])
            # Scores outside the scheduled nine-record observations cannot change the estimate.
            altered = full.copy()
            altered[
                [j for j in range(345) if j + 1 not in {r["board"] for r in rows if len(r["positions"]) == 9}]
            ] = 50.0
            again = batch.draw(altered, x, x.var(1), np.array([ids]), t, k, Draws(), [mode])[mode][0]
            self.assertAlmostEqual(again[0], observed[0])


if __name__ == "__main__":
    unittest.main()
