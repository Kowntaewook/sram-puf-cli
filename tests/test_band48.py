"""Check single-source prediction, billing, conditional sampling and held-out scores."""

import json
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from test_order48 import sample

import band48 as rule


def command(*args, data=None):
    return subprocess.run(
        [sys.executable, "-BS", "src/band48.py", "--format", "json", *args],
        input=json.dumps(data) if data else None,
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


class Live(unittest.TestCase):
    def test_threshold_fallback_and_votes(self):
        flat = [[v] * 36 for v in [3.0] * 30 + [3.25, 3.4, 3.4, 3.5, 4.5, 4.0]]
        self.assertEqual(rule.estimate(flat, 1, [], 345, (1.0, 1.0)), (None, 0, 2))
        flat[1] = [3.4] * 36
        self.assertAlmostEqual(rule.estimate(flat, 1, [], 345, (1.0, 1.0))[0], 3.4)
        for i in range(12):
            for j in rule.INCIDENT[0]:
                flat[i][j] += 0.09
        point, votes, size = rule.estimate(flat, 1, [1, 2], 345, (1.0, 1.0))
        self.assertEqual((votes, size), (12, 3))
        self.assertAlmostEqual(point, 3.4 + 0.02 * (2 / 345 + 343 / 345 * 10 / 34))
        mirrored = [[12 - x for x in p] for p in flat]
        self.assertAlmostEqual(rule.estimate(mirrored, -1, [1, 2], 345, (1.0, 1.0))[0], 12 - point)
        self.assertIsNone(rule.vote([1.0] * 36, 1))

    def test_live_and_cost(self):
        for k in (24, 36):
            data = sample(k)
            before = rule.prior.calculate(data, 345, 0.2, k, scheme="early")
            with patch.object(rule.prior.prior, "weights", side_effect=AssertionError("Joint weights used")):
                after = rule.calculate(data, 345, 0.2, k, scheme="early")
            self.assertTrue(after["band_used"])
            self.assertEqual((after["union_boards"], after["records"]), (36, 324))
            for key in ("lower_pct", "upper_pct", "width_pp"):
                self.assertEqual(before[key], after[key])
            self.assertEqual(after["order48_pct"], before["verification_pct"])
            c = command(
                "--scope",
                "external",
                "--input",
                "-",
                "--total",
                "345",
                "--target-rmse",
                ".2",
                "--stop",
                str(k),
                "--fit",
                "early",
                data=data,
            )
            self.assertEqual(c.returncode, 0, c.stderr)
            self.assertEqual(json.loads(c.stdout)[0]["verification_pct"], after["verification_pct"])
        self.assertEqual(command("--scope", "external", "--input", "-").returncode, 2)
        self.assertEqual(command("--schedule", "--fit", "early").returncode, 2)
        with self.assertRaises(ValueError):
            rule.ratios("both")

    def test_cli_tables(self):
        for view in rule.VIEWS:
            rows = rule.read(view)
            self.assertTrue(rows)
            c = command("--view", view)
            self.assertEqual(c.returncode, 0, c.stderr[:300])
            self.assertTrue(json.loads(c.stdout))


class Evidence(unittest.TestCase):
    def test_matched_and_primary(self):
        for view in ("precision", "cells", "overlap", "supplement", "transfer"):
            rows = rule.read(view)
            for j in range(0, len(rows), 4):
                block = rows[j : j + 4]
                self.assertEqual({r["method"] for r in block}, {"selective48", "order48", "joint", "band48"})
                for key in ("stop", "scenario", "trials", "hits", "coverage_pct", "width_pp", "scheme"):
                    self.assertEqual(len({r[key] for r in block}), 1)
        pairs = rule.read("pairs")
        self.assertEqual(len(pairs), 12)
        self.assertEqual(sum(int(r["supported_gain"]) for r in pairs), 5)
        self.assertTrue(all(float(r["mse_lo"]) > 0 for r in pairs))
        for r in pairs:
            self.assertLess(abs(float(r["bias_pp"])), abs(float(r["previous_bias"])))
            self.assertEqual(
                int(r["trials"]) if r["stop"] != "24" else None,
                {"36": 6000, "all": 40000, "24": None}[r["stop"]],
            )
        self.assertTrue(
            all(
                int(r["peak"]) <= 48 and float(r["added_records"]) == 0 and float(r["added_boards"]) == 0
                for r in rule.read("cost")
            )
        )

    def test_rare_and_coverage(self):
        scores = {(r["phase"], r["group"]): r for r in rule.read("summary") if r["method"] == "band48"}
        for phase, n in (("check", 55), ("confirm", 55), ("overlap", 31), ("completed", 32)):
            cell = scores[phase, "stops"]
            self.assertEqual((int(cell["cells"]), int(cell["pass95"])), (n, n))
            self.assertGreaterEqual(float(cell["simultaneous_min_pct"]), 95)
        for g in ("natural", "24"):
            for col in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct"):
                self.assertEqual(scores["overlap", g][col], scores["completed", g][col])
        (miss,) = [
            r
            for r in rule.read("overlap")
            if r["scenario"] == "drop_17" and r["method"] == "band48" and r["kind"] == "conditional"
        ]
        self.assertEqual((miss["trials"], miss["proposals"], miss["supported"]), ("1", "10000000", "0"))
        rows = [r for r in rule.read("supplement") if r["method"] == "band48"]
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(int(r["trials"]) == 3000 and float(r["coverage_pct"]) >= 95 for r in rows))
        for field, tolerance in (("rmse_pp", 0.003), ("coverage_pct", 2.0)):
            for j in (0, 2):
                self.assertLess(abs(float(rows[j][field]) - float(rows[j + 1][field])), tolerance)

    def test_gaps_and_natural(self):
        for r in rule.read("diagnosis"):
            self.assertAlmostEqual(
                float(r["mse_gap"]), float(r["variance_gap"]) + float(r["squared_bias_gap"])
            )
        for r in rule.read("effects"):
            self.assertAlmostEqual(
                float(r["natural_bias_pp"]), sum(float(r[f"part{n}_pp"]) for n in (24, 36, 48))
            )
        rows = {r["method"]: r for r in rule.read("zoom")}
        self.assertEqual(int(rows["band48"]["trials"]), 400000)
        self.assertLess(float(rows["band48"]["rmse_pp"]), float(rows["selective48"]["rmse_pp"]))
        self.assertGreater(float(rows["band48"]["abs_bias_pp"]), float(rows["selective48"]["abs_bias_pp"]))


class Research(unittest.TestCase):
    def setUp(self):
        try:
            import numpy

            import band48_fit
        except ImportError as e:
            self.skipTest(str(e))
        self.fit = band48_fit
        self.np = numpy

    def test_open_boundary_matches_live(self):
        from band48_batch import proposals

        np = self.np
        y = 0.05 + np.r_[0, 0.001, 0.32, 0.41, 0.25, np.linspace(0.52, 1.85, 31)]
        p = np.repeat(y[:, None], 36, axis=1)
        raw, _, size = rule.estimate(p, 1, [], 345, rule.ratios("early"))
        self.assertEqual((raw, size), (None, 2))
        for sign in (1, -1):
            out, _ = proposals(sign * p, np.arange(36)[None, :], np.zeros((1, 24)), np.array([24]), "early")
            self.assertEqual(out["band48"][1][0], size)

    def test_normalizer(self):
        from itertools import product
        from math import exp, prod

        from band48_rare import normalizer

        np = self.np
        w = np.array([[1, 2], [2, 3], [4, 7]], float)
        base = w[:2].sum(0)
        mass = exp(normalizer(np.array([[0, 1]]), base, w[2] / base)[0])
        allowed = sum(
            prod(w[a, j % 2] for j, a in enumerate(ids))
            for ids in product(range(3), repeat=4)
            if ids.count(2) <= 1
        )
        self.assertAlmostEqual(mass, allowed)

    def test_source_and_unseen_rows(self):
        from band48_batch import proposals

        np = self.np
        rng = np.random.default_rng(434)
        a, b, c = rng.uniform(0, 1, (3, 345, 36)) + np.linspace(2, 4, 345)[None, :, None]
        first = self.fit.calibrate([a, b])
        second = self.fit.calibrate([a, c])
        self.assertEqual(first[0], second[0])
        self.assertNotEqual(first[1], second[1])
        ids = np.arange(36)[None, :]
        before = proposals(a, ids, np.zeros((1, 24)), np.array([24]), "early")
        a[36:] = 99
        after = proposals(a, ids, np.zeros((1, 24)), np.array([24]), "early")
        for method in before[0]:
            np.testing.assert_equal(before[0][method], after[0][method])


if __name__ == "__main__":
    unittest.main()
