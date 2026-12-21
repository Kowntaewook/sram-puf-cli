"""Checks for the reserved-sample switch and paired comparisons."""

import json
import subprocess
import sys
import unittest
from math import sqrt
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import center48
import drift48 as rule
import range48_external
from precision48_method import PREFIX

try:
    import numpy as np

    import drift48_batch as batch
except ModuleNotFoundError as exc:
    if exc.name != "numpy":
        raise
    np = None


def data(values, t):
    plan = center48.plan(154, t, 43)
    return {
        "prefix": [
            {"pairs_pct": [v] * 36, "mismatches": 0, "triple": plan[j]["triple"]}
            for j, v in enumerate(values)
        ],
        "continuation_pct": [],
    }


def cli(*args, stdin=None):
    return json.loads(
        subprocess.check_output(
            [sys.executable, "-BS", "src/drift48.py", "--format", "json", *args],
            cwd=ROOT,
            input=stdin,
            text=True,
        )
    )


class Live(unittest.TestCase):
    def test_count_and_validation(self):
        for t, n in PREFIX.items():
            d = data([5.6, 5.8] * (n // 2), t)
            row = rule.calculate(d, 154, t, 24)
            self.assertEqual(row["choice"], "mean")
            self.assertAlmostEqual(row["verification_pct"], 5.7)
            self.assertEqual((row["union_boards"], row["records"]), (n, 9 * n))
            with self.assertRaises(ValueError):
                rule.calculate(d, 154, t, 36)
            d["prefix"][-1]["pairs_pct"][1] = float("nan")
            with self.assertRaises(ValueError):
                rule.calculate(d, 154, t, 24)

    def test_constant_and_extreme(self):
        for v in (0.0, 3.7):
            d = data([v] * 24, 0.5)
            r = rule.calculate(d, 154, 0.5, 24)
            self.assertTrue(r["singleton_guard"])
            self.assertGreaterEqual(r["upper_pct"], (153 * v + 50) / 154)
            self.assertAlmostEqual(r["conditional_center_pct"], (r["lower_pct"] + r["upper_pct"]) / 2)
            self.assertGreaterEqual(r["lower_pct"], 0)
            d["continuation_pct"] = [v]
            with self.assertRaises(ValueError):
                rule.calculate(d, 154, 0.5, 24)
            d["continuation_pct"] = []
            d["prefix"][13]["triple"] = d["prefix"][0]["triple"]
            with self.assertRaises(ValueError):
                rule.calculate(d, 154, 0.5, 24)
        r = rule.calculate(data([3.7] * 23 + [13.7], 0.5), 154, 0.5, 24)
        self.assertEqual(r["reason"], "tight_core")
        self.assertAlmostEqual(r["verification_pct"], 3.7 + 10 / 24)
        self.assertFalse(r["singleton_guard"])

    def test_wide_and_live_cli(self):
        d = data([2, 6] * 12, 0.5)
        ref = range48_external.balanced(d, 154, 0.5, 24)
        row = cli(
            "--input",
            "-",
            "--scope",
            "external",
            "--total",
            "154",
            "--target-rmse",
            ".5",
            "--stop",
            "24",
            stdin=json.dumps(d),
        )[0]
        self.assertEqual(row["choice"], "balanced")
        for k in ("verification_pct", "conditional_center_pct", "lower_pct", "upper_pct", "records"):
            self.assertEqual(row[k], ref[k])
        self.assertEqual(len(cli("--schedule", "--total", "154", "--target-rmse", ".5", "--seed", "43")), 48)

    @unittest.skipIf(np is None, "Batch replay requires NumPy")
    def test_roundoff_and_two_routes(self):
        for t, n in PREFIX.items():
            for scale in (0, 0.1 * sqrt(n - 1), 0.2 * sqrt(11 * (n - 1) / n), 0.9):
                d = data([1 - scale, 1 + scale] * (n // 2), t)
                y = np.array([[p["pairs_pct"] for p in d["prefix"]]]).mean(2)
                for initial in (False, True):
                    scalar = rule.calculate(d, 154, t, 24, initial=initial)
                    selected, flags, _ = batch.select(y, 154, (4.0, 4.0, 0.6), initial=initial)
                    self.assertEqual(scalar["choice"] == "mean", flags[0])
                    if flags[0]:
                        np.testing.assert_allclose(
                            selected[0],
                            [scalar[k] for k in ("verification_pct", "lower_pct", "upper_pct")],
                            rtol=0,
                            atol=1e-11,
                        )
                    if scale == 0.1 * sqrt(n - 1):
                        self.assertTrue(flags[0])
                    if scale == 0.9:
                        self.assertFalse(flags[0])


class Results(unittest.TestCase):
    def test_reachability_and_replays(self):
        bounds = rule.read("bounds")
        self.assertEqual(len(bounds), 8)
        self.assertTrue(
            all(float(r["stop_se_bound_pp"]) < 0.2 and float(r["reserved_se_bound_pp"]) < 0.1 for r in bounds)
        )
        rows = cli("--view", "cells", "--method", "auto")
        self.assertEqual(len(rows), 32)
        for r in rows:
            self.assertGreaterEqual(r["low_pct"], 95)
            self.assertEqual(r["switches"], r["trials"])
            self.assertEqual(r["trials"], 6000 if r["kind"] == "conditional" else 100000)
            self.assertIn(r["stop"], ("all", 24))
        self.assertEqual(sum(int(r["supported_gain"]) for r in rule.read("paired")), 32)
        for phase in ("original", "repeat"):
            ref = {r["method"]: r for r in cli("--phase", phase)}
            for k in ("abs_bias_pp", "rmse_pp", "width_pp"):
                self.assertLess(ref["auto"][k], ref["balanced"][k])
            self.assertEqual(ref["auto"]["rmse_pp"], ref["mean_t"]["rmse_pp"])
            self.assertEqual(ref["old_new_width"]["coverage_pct"], 0)
            self.assertEqual(ref["mean_old_width"]["coverage_pct"], 100)
            self.assertEqual(ref["mean_t"]["observed95"], 0)
            bill = [r for r in cli("--view", "cost", "--phase", phase) if r["method"] == "auto"]
            self.assertEqual(max(r["peak"] for r in bill), 36)
            self.assertEqual(fmean(r["cycles"] for r in bill), 413.25)

    def test_prior_assignments(self):
        rows = cli("--view", "routing")
        self.assertEqual(sum(r["trials"] for r in rows if r["kind"] == "ordinary"), 29600000)
        self.assertEqual(sum(r["trials"] for r in rows if r["kind"] == "conditional"), 2220000)
        for r in rows:
            self.assertFalse(rule.choose(r["min_se_pp"], r["min_core_pp"], PREFIX[r["target"]]))
            self.assertEqual(r["switches"], 0)
        self.assertTrue(cli("--view", "routing", "--change", "lower_mix"))
        hist = cli("--view", "history")
        self.assertEqual(sum(r["cells"] for r in hist), 3552)
        self.assertGreaterEqual(min(r["global_low_pct"] for r in hist), 95)

    def test_followup_and_limitations(self):
        rows = cli("--view", "follow", "--method", "auto")
        by_stop = [r for r in rows if r["stop"] != "all" and r["supported"]]
        self.assertEqual(len(by_stop), 55)
        self.assertEqual({r["stop"] for r in by_stop}, {24, 36, 48})
        self.assertGreaterEqual(min(r["low_pct"] for r in by_stop), 95)
        self.assertEqual(sorted(r["trials"] for r in rows if not r["supported"]), [15, 305])
        extra = [r for r in by_stop if r["kind"] == "conditional"]
        self.assertEqual([r["trials"] for r in extra], [3000, 3000])
        ref = cli("--view", "follow", "--method", "balanced", "--kind", "conditional")
        self.assertTrue(all(r["rmse_pp"] > b["rmse_pp"] for r, b in zip(extra, ref, strict=True)))
        self.assertEqual(min(r["coverage_pct"] for r in cli("--view", "stress", "--method", "auto")), 0)


if __name__ == "__main__":
    unittest.main()
