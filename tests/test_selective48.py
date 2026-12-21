"""Contracts for low-dispersion selection after the first precision check."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import boot
import center48
import drift48
import selective48 as rule

try:
    import numpy as np

    import selective48_study as study
except ModuleNotFoundError as error:
    if error.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args, stdin=None):
    return json.loads(
        subprocess.check_output(
            [sys.executable, "-BS", "src/selective48.py", "--format", "json", *args],
            cwd=ROOT,
            input=stdin,
            text=True,
        )
    )


def sample(level=3.5):
    rows = [
        {"pairs_pct": [level] * 36, "mismatches": 0, "triple": s["triple"]}
        for s in center48.plan(345, 0.2, 43)[:36]
    ]
    return {"prefix": rows, "continuation_pct": []}


def triple_indices(row):
    return boot.TRIPLE_PAIRS[boot.INDEX[tuple(sorted(i - 1 for i in row["triple"]))]]


class Live(unittest.TestCase):
    def test_singleton_guard_has_priority(self):
        d = sample()
        row = d["prefix"][0]
        special = row["triple"][0] - 1
        row["pairs_pct"] = [15.75 if special in p else 0 for p in boot.PAIRS]
        old = drift48.calculate(d, 345, 0.2, 36)
        new = rule.calculate(d, 345, 0.2, 36)
        self.assertTrue(new["singleton_guard"])
        self.assertEqual(new["selected_slots"], [])
        for k in ("verification_pct", "lower_pct", "upper_pct", "records"):
            self.assertEqual(old[k], new[k])

    def test_actual_stop_and_cost(self):
        d = sample()
        d["prefix"][4]["pairs_pct"] = [8.9] * 36
        row = cli(
            "--input",
            "-",
            "--scope",
            "external",
            "--total",
            "345",
            "--target-rmse",
            "0.2",
            "--stop",
            "36",
            stdin=json.dumps(d),
        )[0]
        self.assertEqual(row["selected_slots"], [5])
        self.assertAlmostEqual(row["conditional_center_pct"], 3.5 + 5.4 / 345)
        self.assertLessEqual(row["lower_pct"], row["verification_pct"])
        self.assertGreaterEqual(row["upper_pct"], row["verification_pct"])
        self.assertEqual((row["union_boards"], row["records"]), (36, 324))
        for k in (24, 48):
            with self.assertRaises(ValueError):
                rule.calculate(d, 345, 0.2, k)
        d["continuation_pct"] = [0.0]
        with self.assertRaises(ValueError):
            rule.calculate(d, 345, 0.2, 36)

    def test_no_future_scores(self):
        d = sample()
        d["prefix"][-1]["pairs_pct"] = [3.6] * 36
        new = rule.calculate(d, 345, 0.2, 24)
        self.assertEqual(new["choice"], "mean")
        self.assertAlmostEqual(new["verification_pct"], 3.5 + 0.1 / 36)
        self.assertEqual(new["union_boards"], 36)
        with self.assertRaises(ValueError):
            rule.calculate(d, 345, 0.2, 36)

    def test_reweighting_and_blend(self):
        y = [6.0, 1.0] + [3.0] * 34
        p, c, h, w = rule.corrected(y, [0, 1], 345, 0.1, 6.0)
        self.assertAlmostEqual(c, 3.0 + 1 / 345)
        self.assertEqual(w, 0)
        self.assertEqual(p, c)
        self.assertEqual(h, 0.05)
        self.assertAlmostEqual(rule.corrected(y, [0, 1], 345, 0.1, c + 0.02)[0], c + 0.01)
        self.assertEqual(rule.corrected(y, [0, 1], 345, 0.1, c + 0.18)[3], 0)
        self.assertEqual(rule.influential([9.0, 1.0] + [5.0] * 22), [0])
        self.assertEqual(rule.influential([10.0, 0.0] + [5.0] * 22), [0, 1])

    @unittest.skipIf(np is None, "Requires NumPy and SciPy")
    def test_tied_triple_slots(self):
        d = sample(2.9)
        for i, row in enumerate(d["prefix"][:3]):
            row["pairs_pct"] = [3.0 + i / 2] * 36
            values = [6.103333333333333] * 3 if i < 2 else [6.1, 6.11, 6.1]
            for j, v in zip(triple_indices(row), values, strict=True):
                row["pairs_pct"][j] = v
        scalar = rule.calculate(d, 345, 0.2, 36)
        y = np.array([r["pairs_pct"] for r in d["prefix"]])
        z = np.array([v[list(triple_indices(r))].mean() for v, r in zip(y, d["prefix"], strict=True)])
        batch = study.predictions(y.mean(1)[None, :], z[None, :], 345, 0.2, 36)[0]["selective48"]
        self.assertEqual(scalar["selected_slots"], [1, 2])
        np.testing.assert_allclose(
            batch[0], [scalar[k] for k in ("verification_pct", "lower_pct", "upper_pct")], atol=1e-10, rtol=0
        )


class MatchedResults(unittest.TestCase):
    def test_rare_and_stop_coverage(self):
        for phase in ("original", "repeat", "fresh"):
            cells = cli("--view", "cells", "--method", "selective48", "--phase", phase)
            ref = cli("--view", "cells", "--method", "drift48", "--phase", phase)
            rare = [r for r in cells if r["kind"] == "conditional"]
            self.assertEqual([r["trials"] for r in rare], [3000, 3000])
            self.assertTrue(all(r["target"] == 0.2 and r["stop"] == 36 for r in rare))
            self.assertEqual(len([r for r in cells if r["stop"] == "all"]), 48)
            self.assertEqual(sum(not r["supported"] for r in cells), 2)
            stops = [(a, b) for a, b in zip(cells, ref, strict=True) if a["supported"] and a["stop"] != "all"]
            self.assertEqual(len(stops), 55)
            self.assertEqual({a["stop"] for a, _ in stops}, {24, 36, 48})
            for a, b in stops:
                self.assertEqual(
                    (a["scenario"], a["target"], a["stop"]), (b["scenario"], b["target"], b["stop"])
                )
                self.assertGreaterEqual(a["coverage_pct"], 95)
                for k in ("rmse_pp", "abs_bias_pp", "width_pp"):
                    self.assertLessEqual(a[k], b[k] + 1e-12)
                    if a["kind"] == "conditional":
                        self.assertLess(a[k], b[k])
            row = cli("--phase", phase, "--method", "selective48", "--group", "stops")[0]
            self.assertEqual(row["pass95"], 55)
            self.assertGreaterEqual(row["simultaneous_min_pct"], 95)
        pairs = cli("--view", "paired", "--method", "drift48")
        self.assertEqual(len(pairs), 6)
        self.assertTrue(all(r["supported_gain"] for r in pairs))

    def test_transfer_and_natural_tradeoffs(self):
        for phase in ("repeat", "fresh"):
            rows = cli("--phase", phase, "--view", "transfer", "--method", "selective48")
            self.assertEqual(len(rows), 10)
            self.assertTrue(all(r["coverage_pct"] >= 95 for r in rows))
            old = cli("--view", "transfer", "--phase", phase, "--method", "drift48")
            self.assertTrue(any(r["rmse_pp"] > o["rmse_pp"] for r, o in zip(rows, old, strict=True)))
        for row in cli("--view", "marginal"):
            self.assertAlmostEqual(sum(row[f"contribution{k}_pp"] for k in (24, 36, 48)), row["bias_pp"])
            self.assertEqual(row["trials"], 20000)
            self.assertLess(row["reached36"], 3000)
        natural = {r["method"]: r for r in cli("--group", "natural", "--phase", "fresh")}
        self.assertGreater(natural["selective48"]["abs_bias_pp"], natural["drift48"]["abs_bias_pp"])
        self.assertLess(natural["selective48"]["rmse_pp"], natural["drift48"]["rmse_pp"])
        first = cli("--first", "--method", "selective48", "--phase", "repeat", "--group", "stops")[0]
        self.assertLess(first["simultaneous_min_pct"], 95)

    def test_cost_and_history(self):
        self.assertEqual(max(r["peak"] for r in cli("--view", "cost")), 48)
        old = cli("--view", "history")
        self.assertEqual(sum(r["cells"] for r in old), 3552)
        self.assertTrue(all(r["coverage_min"] >= 95 for r in old))
        for r in drift48.read("routing"):
            if r["target"] == "0.2" and r["stop"] == "36":
                self.assertGreaterEqual(float(r["min_se_pp"]) + rule.EPS, rule.HISTORY_SE)
        m3 = cli("--view", "m3_summary", "--group", "stops")
        self.assertTrue(all(r["pass95"] == 8 for r in m3))
        for a, b in zip(m3[::2], m3[1::2], strict=True):
            self.assertEqual(a["rmse_pp"], b["rmse_pp"])
            self.assertLess(b["width_pp"], a["width_pp"])
        bills = cli("--view", "bills", "--method", "selective48")
        self.assertEqual(max(r["peak"] for r in bills), 36)
        self.assertEqual(sum(r["cycles"] for r in bills) / len(bills), 413.25)


if __name__ == "__main__":
    unittest.main()
