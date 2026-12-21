"""Reduced archive, assigned slots, invoice and matched replay contracts."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from test_native48 import high

import lean48 as rule
import lean48_audit as audit


def source():
    return [{"board": i + 1, "pairs_pct": [1.5] * 3 if i % 2 == 0 else [6.0] * 36} for i in range(345)]


def linked(peak=True):
    d = high(peak)
    for i, row in enumerate(d["prefix"], 1):
        row["board"] = i
    return d


def cli(*args, data=None):
    return subprocess.run(
        [sys.executable, "-BS", "src/lean48.py", "--format", "json", *args],
        cwd=ROOT,
        input=json.dumps(data) if data else None,
        text=True,
        capture_output=True,
        check=False,
    )


class Live(unittest.TestCase):
    def test_screen_and_archive_cost(self):
        self.assertEqual(rule.SCREEN, (3, 7, 29))
        r = source()
        self.assertEqual(rule.history(r)[1], 173 * 3 + 172 * 9)
        self.assertEqual(rule.history(r), rule.history(r[::-1]))
        for bad in ([], r[:-1], r[1:] + r[1:2], r[:-1] + [{"board": True, "pairs_pct": [1] * 3}]):
            with self.assertRaises(ValueError):
                rule.history(bad)
        for x in ([3, 2, 2], [1.0] * 36, [float("nan")] * 3, [True] * 3, [1.5, 2.0]):
            with self.assertRaises(ValueError):
                rule.history([{"board": 1, "pairs_pct": x}] + r[1:])
        r[0]["pairs_pct"] = [2.0] * 36
        r[0]["pairs_pct"][29] = 3.0
        self.assertEqual(rule.history(r)[1], 173 * 3 + 172 * 9 + 6)

    def test_live_without_old_archive(self):
        ref = rule.history(source())
        for peak in (True, False):
            baseline = rule.selective48.calculate(high(peak), 345, 0.2, 48)
            with patch.object(rule.old, "params", side_effect=AssertionError("Full history used")):
                r = rule.calculate(linked(peak), 345, 0.2, 48, reference=ref)
            self.assertEqual((r["union_boards"], r["records"]), (48, 360))
            self.assertEqual(r["reference_records"], ref[1])
            self.assertAlmostEqual(r["width_pp"], baseline["width_pp"])
            self.assertAlmostEqual((r["lower_pct"] + r["upper_pct"]) / 2, r["verification_pct"])
            self.assertEqual(r["record_peak"], int(peak))
            self.assertLessEqual(abs(r["paired_change_pp"]), 0.025 + 1e-12)

    def test_invalid_links_and_stop(self):
        ref = rule.history(source())
        for k in (None, True, 0, 2, 346):
            d = linked()
            d["prefix"][0]["board"] = k
            with self.assertRaises(ValueError):
                rule.calculate(d, 345, 0.2, 48, reference=ref)
        for d, total, k in ((high(), 345, 48), (linked(), 344, 48), (linked(), 345, 36)):
            with self.assertRaises(ValueError):
                rule.calculate(d, total, 0.2, k, reference=ref)

    def test_command(self):
        args = (
            "--scope",
            "external",
            "--input",
            "-",
            "--target-rmse",
            ".2",
            "--total",
            "345",
            "--stop",
            "48",
        )
        self.assertEqual(cli(*args, data=linked()).returncode, 2)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "source.json"
            path.write_text(json.dumps(source()))
            result = cli(*args, "--reference-file", str(path), data=linked())
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(json.loads(result.stdout)[0]["method"], "lean48")
        sched = cli("--schedule", "--target-rmse", ".2", "--total", "345", "--seed", "24")
        self.assertEqual(sched.returncode, 0, sched.stderr)
        self.assertEqual(len({r["board"] for r in json.loads(sched.stdout)}), 48)

    def test_batch_reference_isolation(self):
        try:
            import numpy as np
        except ImportError:
            self.skipTest("Optional replay dependency")
        import lean48_batch as batch
        import lean48_design as design

        x = np.ones((345, 36))
        x[1::2] = 6
        a, n = batch.screen(x)
        x[::2, 0] = 99
        b, m = batch.screen(x)
        self.assertEqual(n, m)
        np.testing.assert_array_equal(a, b)
        self.assertEqual(design.scheme(0), "late")
        for i, ix in enumerate((*design.windows.EXTRA, *design.ADDED), 20):
            ids = set(range(1, 10) if design.scheme(i) == "early" else range(10, 19))
            self.assertTrue(ids.isdisjoint(ix))
        ids = np.arange(36)[None, :]
        p = np.zeros_like(x)
        p[:36] = [r["pairs_pct"] for r in high()["prefix"]]
        z, d, _ = batch.parts(batch.features(p), ids)
        val = batch.estimate(a, ids, z, d)[0]
        p[36:] = 99
        z, d, _ = batch.parts(batch.features(p), ids)
        np.testing.assert_array_equal(val, batch.estimate(a, ids, z, d)[0])


class Evidence(unittest.TestCase):
    def test_original_loss_keys(self):
        bad = audit.losses()
        self.assertEqual(len(bad), 46)
        self.assertEqual({audit.key(r) for r in rule.read("diagnosis")}, bad)
        for r in rule.read("diagnosis"):
            self.assertAlmostEqual(
                sum(float(r[k]) for k in ("source_gap_pp", "update_pp", "weight_pp")),
                float(r["native_bias_pp"]),
            )
        for m in ("lean48", "native48", "band48"):
            rows = [
                r
                for r in rule.read("cells")
                if r["method"] == m and r["phase"] == "raw" and r["group"] == "loss46"
            ]
            self.assertEqual({audit.key(r) for r in rows}, bad)

    def test_cells_and_cost(self):
        for phase, n in (("raw", 20), ("held", 2), ("extra", 2)):
            cells = [r for r in rule.read("cells") if r["phase"] == phase and r["method"] == "lean48"]
            self.assertEqual(len(cells), 16 * n)
            self.assertEqual(len({audit.key(r) for r in cells}), 16 * n)
            for r in cells:
                self.assertGreaterEqual(float(r["coverage_pct"]), 95)
                if r["stop"] in ("24", "36"):
                    self.assertEqual((r["kind"], r["trials"]), ("conditional", "3000"))
                else:
                    self.assertEqual(r["kind"], "ordinary")
                    self.assertGreaterEqual(int(r["trials"]), 3000)
        for r in rule.read("cost"):
            self.assertLessEqual(int(r["peak"]), 48)
            self.assertEqual((r["added_boards"], r["added_records"]), ("0", "0"))
            self.assertIn(int(r["reference_records"]), (2103, 2115))
            self.assertEqual(sum(int(r["stop" + str(k)]) for k in (24, 36, 48)), 20000)
        self.assertTrue(all(float(r["max_change_pp"]) < 1e-12 for r in rule.read("width")))
        self.assertEqual(len(rule.read("paired")), 768)
        self.assertEqual(rule.read("follow")[0]["trials"], "30000")

    def test_json_views(self):
        for name in rule.VIEWS:
            r = cli("--view", name)
            self.assertEqual(r.returncode, 0, r.stderr[:200])
            self.assertTrue(json.loads(r.stdout))


if __name__ == "__main__":
    unittest.main()
