"""Inventory, no-history calculator, conditional coverage and variance contracts."""

import json
import math
import shutil
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from statistics import fmean
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import quota48 as q
import quota48_audit as audit


def sample(mode, t, stop, seed=123):
    pilot = {24: [1.0, 1.0, 1.0], 36: [0.0, 0.0, t * math.sqrt(90)], 48: [0.0, 0.0, 10.0]}[stop]
    data = q.schedule(seed, t, mode, pilot)
    for i, r in enumerate(data):
        r["score_pct"] = pilot[i] if i < 3 else r["board"] / 10
    return data


class Live(unittest.TestCase):
    def test_all_charges_and_residual_weights(self):
        for mode in q.MODES:
            for t, n in q.PREFIX.items():
                for k in (24, 36, 48):
                    with self.subTest(mode=mode, t=t, stop=k):
                        data = sample(mode, t, k)
                        out = q.calculate(data, 123, t, mode)
                        self.assertEqual(
                            (out["stop"], out["union_boards"], out["reference_records"]), (k, max(k, n), 0)
                        )
                        self.assertEqual(len({r["board"] for r in data}), max(k, n))
                        self.assertEqual(out["records"], sum(len(r["positions"]) for r in data))
                        self.assertEqual(out["records"], 9 * n + 3 * max(0, k - n))
                        for i, r in enumerate(data):
                            pos = r["positions"]
                            self.assertTrue(1 <= min(pos) <= max(pos) <= 9)
                            self.assertEqual(len(set(pos)), 9 if i < n else 3)
                        known = sum(r["score_pct"] for r in data[:3])
                        for g, m in zip(q.STRATA, q.SIZES, strict=True):
                            count = sum(r["stratum"] == g for r in data[:3])
                            known += (m - count) * fmean(
                                r["score_pct"] for r in data[3:] if r["stratum"] == g
                            )
                        self.assertAlmostEqual(out["verification_pct"], known / 345)
                        self.assertLessEqual(out["lower_pct"], known / 345)
                        self.assertGreaterEqual(out["upper_pct"], known / 345)

    def test_reject_extra_or_changed_measurements(self):
        for change in (
            {"score_pct": float("nan")},
            {"score_pct": True},
            {"score_pct": 56.0},
            {"reference": 0},
            {"positions": [1, 2, 3]},
            {"stratum": "other"},
            {"board": False},
        ):
            data = sample("quota48", 0.2, 48)
            data[3].update(change)
            with self.assertRaises(ValueError):
                q.calculate(data, 123, 0.2, "quota48")
        data = sample("quota48", 0.2, 48)
        for invalid in (data[:-1], data + data[:1], data[::-1]):
            with self.assertRaises(ValueError):
                q.calculate(invalid, 123, 0.2, "quota48")
        with self.assertRaises(ValueError):
            q.calculate(data, 122, 0.2, "quota48")

    def test_even_without_files(self):
        q.allocation.cache_clear()
        with patch.object(q, "read", side_effect=AssertionError("unexpected table")):
            out = q.calculate(sample("even", 0.5, 36), 123, 0.5, "even")
            self.assertAlmostEqual(out["width_pp"], 9 / math.sqrt(33))

    def test_standalone_cli(self):
        with tempfile.TemporaryDirectory() as d:
            base = Path(d)
            (base / "src").mkdir()
            file = base / "src" / "quota48.py"
            shutil.copyfile(q.__file__, file)
            folder = base / "results" / "quota48"
            folder.mkdir(parents=True)
            shutil.copyfile(q.OUT / "plans.csv", folder / "plans.csv")
            cmd = [sys.executable, "-IS", str(file), "--seed", "123", "--target-rmse", ".4"]
            data = sample("quota48", 0.4, 48)
            pilots = json.loads(subprocess.check_output([*cmd, "--schedule"]))
            full = json.loads(subprocess.check_output([*cmd, "--schedule", "--pilot", "0", "0", "10"]))
            self.assertEqual(pilots, full[:3])
            self.assertEqual(len(full), 48)
            result = json.loads(
                subprocess.check_output([*cmd, "--input", "-"], input=json.dumps(data).encode())
            )
            self.assertEqual(result, [q.calculate(data, 123, 0.4, "quota48")])

    def test_reports_parse(self):
        for view in q.VIEWS:
            rows = json.loads(
                subprocess.check_output(
                    [sys.executable, "-IS", q.__file__, "--view", view, "--format", "json"]
                )
            )
            self.assertEqual(len(rows), len(q.read(view)))


class Results(unittest.TestCase):
    def test_audit(self):
        rows = list(audit.diagnosis())
        self.assertEqual({audit.key(r) for r in rows}, audit.selected())
        self.assertEqual(Counter(r["group"] for r in rows), {"with_01": 27, "without_01": 59, "nine": 9})
        for r in rows:
            self.assertAlmostEqual(r["gap_pp"] + r["restored_pp"] + r["update_pp"], r["lean_bias_pp"])
            self.assertAlmostEqual(
                r["bias_square_change"] + r["variance_change"],
                r["lean_rmse_pp"] ** 2 - r["native_rmse_pp"] ** 2,
            )
            self.assertLess(r["variance_change"], 0)
            if r["group"] == "nine":
                self.assertEqual(r["scenario"], "second_with_last")
                self.assertGreater(r["mse_change"], 0)

    def test_costs(self):
        rows = q.read("cost")
        self.assertEqual(len(rows), 192)
        cost = {}
        for r in rows:
            n = int(r["reserved"])
            self.assertEqual(sum(int(r[f"stop{k}"]) for k in (24, 36, 48)), 20000)
            self.assertEqual(sum(int(r[f"paid{k}"]) for k in (24, 30, 36, 48)), 20000)
            b = sum(k * int(r[f"paid{k}"]) for k in (24, 30, 36, 48)) / 20000
            self.assertAlmostEqual(b, float(r["boards"]))
            self.assertAlmostEqual(9 * n + 3 * (b - n), float(r["records"]))
            self.assertLessEqual(int(r["peak"]), 48)
            key = r["scenario"], r["target"]
            if r["design"] == "original":
                cost[key] = b
            else:
                self.assertLess(b, cost[key])

    def test_coverage_by_decision_and_paid_boards(self):
        for view, expected in [("cells", 288), ("paid", 264)]:
            for mode in q.MODES:
                rows = [r for r in q.read(view) if r["method"] == mode and r["stop"] != "all"]
                self.assertEqual(len({audit.key(r) for r in rows}), expected)
                for r in rows:
                    coverage = 100 * int(r["hits"]) / int(r["trials"])
                    self.assertAlmostEqual(coverage, float(r["coverage_pct"]))
                    self.assertGreaterEqual(coverage, float(r["low_pct"]))
                    self.assertGreaterEqual(float(r["low_pct"]), 95)
                    self.assertGreaterEqual(int(r["trials"]), 3000)
                    if view == "paid":
                        self.assertGreaterEqual(int(r["stop"]), q.PREFIX[float(r["target"])])
                    else:
                        self.assertEqual(int(r["reference_records"]), 0)

    def test_ordinary_and_conditional(self):
        cells = q.read("cells")
        self.assertEqual(len(cells), 1536)
        for r in cells:
            if r["stop"] == "all":
                self.assertEqual(int(r["trials"]), 20000)
            elif r["stop"] != "48":
                self.assertEqual(int(r["trials"]), 6000 if r["method"] in q.MODES else 3000)
        for m in ("simple", "lean48", *q.MODES):
            rows = [r for r in cells if r["method"] == m and r["phase"] == "raw" and r["stop"] != "all"]
            (result,) = [
                r
                for r in q.read("summary")
                if r["method"] == m and r["phase"] == "raw" and r["group"] == "stops"
            ]
            self.assertEqual(len(rows), 240)
            for k in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_pct", "excess_pp", "deficit_pp"):
                self.assertAlmostEqual(fmean(float(r[k]) for r in rows), float(result[k]))

    def test_precision_and_tradeoff(self):
        rows = [
            r
            for r in q.read("precision")
            if r["phase"] == "raw" and r["stop"] != "all" and r["method"] == "quota48"
        ]
        self.assertEqual(len(rows), 240)
        self.assertEqual(sum(int(r["bound_above_lean"]) for r in rows), 132)
        for r in rows:
            self.assertLessEqual(float(r["optimistic_rmse_pp"]), float(r["analytic_rmse_pp"]))
            self.assertLess(abs(float(r["bias_pp"])), 5 * float(r["mcse_pp"]))
        self.assertLess(
            abs(fmean(float(r["observed_rmse_pp"]) - float(r["analytic_rmse_pp"]) for r in rows)), 0.0005
        )
        losses = [
            r
            for r in q.read("changes")
            if r["method"] == "quota48" and r["reference"] == "lean48" and r["group"] == "loss9"
        ]
        self.assertEqual(len(losses), 9)
        self.assertTrue(all(float(r["abs_change_pp"]) < 0 < float(r["rmse_change_pp"]) for r in losses))


if __name__ == "__main__":
    unittest.main()
