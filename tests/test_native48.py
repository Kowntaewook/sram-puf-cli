"""Unscaled panel follow-up, separate simulated route and frozen evidence."""

import json
import subprocess
import sys
import unittest
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from test_order48 import sample

import native48 as rule


def high(peak=True):
    data = sample(36)
    for i, row in enumerate(data["prefix"]):
        value = (0.1, 2.4, 5.2, 7.8)[i % 4]
        row["pairs_pct"] = [value + 1.8 * (peak and j in rule.prior.INCIDENT[0]) for j in range(36)]
    data["continuation_pct"] = [1.5] * 12
    return data


def run_cli(*args, data=None):
    return subprocess.run(
        [sys.executable, "-BS", "src/native48.py", "--format", "json", *args],
        check=False,
        input=json.dumps(data) if data else None,
        text=True,
        cwd=ROOT,
        capture_output=True,
    )


class Live(unittest.TestCase):
    def test_leave_one_record_out(self):
        p = [j * j / 100 for j in range(36)]
        y, _, diffs = rule.profile(p)
        for group, d in zip(rule.prior.INCIDENT, diffs, strict=True):
            self.assertAlmostEqual(y - d, fmean(v for j, v in enumerate(p) if j not in group))
        self.assertEqual(rule.profile([0.5] * 36)[1], -1)
        self.assertEqual(rule.profile([float(j == 0) for j in range(36)])[1], -1)

    def test_minimum_votes_and_tie(self):
        cal = rule.params("early")

        def votes(a, b):
            v = [0] * a + [1] * b + [-1] * (24 - a - b)
            return rule.predict([(1.5, j, [0] * 9) for j in v], cal)

        self.assertEqual(votes(7, 0)[1], 0)
        self.assertEqual(votes(8, 0)[1], 1)
        self.assertEqual(votes(8, 8)[1], 0)
        self.assertEqual(votes(8, 0)[0], cal[0])
        self.assertRaises(ValueError, rule.params, "both")

    def test_peak_moves_center_only(self):
        for peak in (True, False):
            data = high(peak)
            base = rule.prior.calculate(data, 345, 0.2, 48, scheme="early")
            row = rule.calculate(data, 345, 0.2, 48, scheme="early")
            self.assertEqual(row["record_peak"], int(peak))
            self.assertEqual((row["union_boards"], row["records"]), (48, 360))
            self.assertAlmostEqual(row["width_pp"], base["width_pp"])
            self.assertEqual(row["lower_pct"] != base["lower_pct"], peak)
            if peak:
                self.assertAlmostEqual(row["verification_pct"], row["conditional_center_pct"])
            self.assertLessEqual(row["lower_pct"], row["verification_pct"])
            self.assertLessEqual(row["verification_pct"], row["upper_pct"])
            other = rule.calculate(data, 344, 0.2, 48, scheme="early")
            self.assertFalse(other["native_used"])
            self.assertEqual(other["verification_pct"], other["band48_pct"])

    def test_separate_simulation_and_early_invoice(self):
        for k in (24, 36):
            data = sample(k)
            base = rule.prior.calculate(data, 345, 0.2, k, scheme="late")
            raw = rule.calculate(data, 345, 0.2, k, scheme="late")
            sim = rule.compressed(data, 345, 0.2, k, scheme="late")
            self.assertEqual(raw["verification_pct"], base["verification_pct"])
            self.assertTrue(sim["native_used"])
            self.assertAlmostEqual(
                sim["verification_pct"],
                base["verification_pct"]
                + rule.params("late")[3] * (base["order48_pct"] - base["verification_pct"]),
            )
            for r in (raw, sim):
                self.assertEqual((r["union_boards"], r["records"]), (36, 324))
                for key in ("lower_pct", "upper_pct"):
                    self.assertEqual(r[key], base[key])

    def test_explicit_source_and_mode(self):
        args = (
            "--scope",
            "external",
            "--input",
            "-",
            "--total",
            "345",
            "--target-rmse",
            ".2",
            "--stop",
            "24",
        )
        self.assertEqual(run_cli(*args, data=sample(24)).returncode, 2)
        self.assertEqual(run_cli("--compressed", "--schedule").returncode, 2)
        p = run_cli(*args, "--fit", "early", "--compressed", data=sample(24))
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(json.loads(p.stdout)[0]["choice"], "mixture")

    def test_batch_uses_paid_prefix_only(self):
        try:
            import numpy as np
        except ImportError:
            self.skipTest("Optional replay dependency")
        import native48_batch as batch
        import native48_windows as windows

        p = np.zeros((345, 36))
        p[:36] = [r["pairs_pct"] for r in high()["prefix"]]
        ids = np.arange(36)[None, :]
        old = batch.projection(p, ids, "early")
        p[36:] = 99.0
        for x, y in zip(old, batch.projection(p, ids, "early"), strict=True):
            np.testing.assert_array_equal(x, y)
        scalar = rule.calculate(high(), 345, 0.2, 48, scheme="early")
        self.assertAlmostEqual(old[0][0], scalar["verification_pct"])
        for i, indices in enumerate(windows.EXTRA, 20):
            source = range(1, 10) if windows.scheme(i) == "early" else range(10, 19)
            self.assertTrue(set(indices).isdisjoint(source))


class Evidence(unittest.TestCase):
    def test_all_views_offline(self):
        for name in rule.VIEWS:
            p = run_cli("--view", name)
            self.assertEqual(p.returncode, 0, p.stderr[:250])
            self.assertTrue(json.loads(p.stdout))

    def test_primary_families(self):
        for phase, n in (("raw", 20), ("held", 2)):
            rows = [
                r
                for r in rule.read("raw")
                if r["primary"] == "1" and r["phase"] == phase and r["method"] == "native48"
            ]
            keys = {(r["scenario"], r["target"], r["stop"]) for r in rows}
            self.assertEqual(len(rows), 16 * n)
            self.assertEqual(len(keys), len(rows))
            for k in ("all", "24", "36", "48"):
                g = [r for r in rows if r["stop"] == k]
                self.assertEqual(len(g), 4 * n)
                for r in g:
                    early = k in ("24", "36")
                    self.assertEqual(r["kind"], "conditional" if early else "ordinary")
                    self.assertGreaterEqual(int(r["trials"]), 3000)
                    self.assertGreaterEqual(float(r["coverage_pct"]), 95)
                    if early:
                        self.assertEqual(int(r["trials"]), 3000)
                group = "natural" if k == "all" else k
                (summary,) = [
                    r
                    for r in rule.read("summary")
                    if r["method"] == "native48" and r["phase"] == phase and r["group"] == group
                ]
                self.assertAlmostEqual(
                    float(summary["simultaneous_min_pct"]), min(float(r["low_pct"]) for r in g)
                )

    def test_six_and_conservation(self):
        six = rule.read("diagnosis")
        self.assertEqual(len(six), 6)
        for r in six:
            self.assertAlmostEqual(
                float(r["ratio_error_pp"]) + float(r["remainder_pp"]), float(r["band_bias_pp"])
            )
        for phase in ("raw", "compressed"):
            self.assertEqual(
                {(r["scenario"], r["stop"]) for r in six},
                {(r["scenario"], r["stop"]) for r in rule.read("stress") if r["phase"] == phase},
            )
        for r in rule.read("cost"):
            self.assertLessEqual(int(r["peak"]), 48)
            self.assertEqual((r["added_boards"], r["added_records"]), ("0", "0"))
            self.assertEqual(sum(int(r["stop" + k]) for k in ("24", "36", "48")), 20000)
        self.assertEqual(len(rule.read("paired")), 412)
        self.assertTrue(all(float(r["max_change_pp"]) < 1e-12 for r in rule.read("width")))


if __name__ == "__main__":
    unittest.main()
