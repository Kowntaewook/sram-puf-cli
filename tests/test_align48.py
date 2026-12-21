"""Matched results and measurement contracts for the joint conditional fit."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import align48 as rule
import boot
import center48


def cli(*args, data=None):
    return json.loads(
        subprocess.check_output(
            [sys.executable, "-BS", "src/align48.py", "--format", "json", *args],
            input=json.dumps(data) if data else None,
            cwd=ROOT,
            text=True,
        )
    )


def sample(stop, change=lambda x: x):
    values = [3 + j * 0.04 for j in range(36)]
    values[1] = 3.001
    if stop == 36:
        values[7] = 8.7
    return {
        "prefix": [
            {"pairs_pct": [change(v)] * 36, "mismatches": 0, "triple": s["triple"]}
            for v, s in zip(values, center48.plan(345, 0.2, 43)[:36], strict=True)
        ],
        "continuation_pct": [],
    }


class Live(unittest.TestCase):
    def test_observations(self):
        for k in (24, 36):
            d = sample(k)
            old = rule.prior.calculate(d, 345, 0.2, k)
            r = cli(
                "--scope",
                "external",
                "--input",
                "-",
                "--total",
                "345",
                "--target-rmse",
                "0.2",
                "--stop",
                str(k),
                data=d,
            )[0]
            self.assertTrue(r["aligned"])
            self.assertEqual((r["union_boards"], r["records"]), (36, 324))
            self.assertEqual(r["selective48_pct"], old["verification_pct"])
            for field in ("lower_pct", "upper_pct", "width_pp"):
                self.assertEqual(r[field], old[field])
            self.assertLessEqual(r["lower_pct"], r["verification_pct"])
            self.assertGreaterEqual(r["upper_pct"], r["verification_pct"])
            with self.assertRaises(ValueError):
                rule.calculate(d, 345, 0.2, 60 - k)
            for fn in (lambda x: x - 0.2, lambda x: 12 - x):
                moved = rule.calculate(sample(k, fn), 345, 0.2, k)
                self.assertAlmostEqual(fn(r["verification_pct"]), moved["verification_pct"], places=10)

    def test_third_block_triples_not_used_at_24(self):
        d = sample(24)
        old = rule.calculate(d, 345, 0.2, 24)
        row = d["prefix"][-1]
        col = boot.INDEX[tuple(sorted(i - 1 for i in row["triple"]))]
        for j in boot.TRIPLE_PAIRS[col]:
            row["pairs_pct"][j] += 1.1
        for j in set(range(36)) - set(boot.TRIPLE_PAIRS[col]):
            row["pairs_pct"][j] -= 0.1
        new = rule.calculate(d, 345, 0.2, 24)
        self.assertAlmostEqual(old["verification_pct"], new["verification_pct"])
        d["continuation_pct"] = [0.0]
        with self.assertRaises(ValueError):
            rule.calculate(d, 345, 0.2, 24)

    def test_previous_guards(self):
        self.assertEqual(rule.direction([2.0] * 18 + [3.0] * 18), 0)
        self.assertEqual(rule.direction([1.0] * 34 + [2.0, 2.1]), 0)
        d = sample(24, lambda v: 0.0)
        row = rule.calculate(d, 345, 0.2, 24)
        self.assertTrue(row["singleton_guard"])
        self.assertFalse(row["aligned"])
        self.assertEqual(row["verification_pct"], 0)


class Evidence(unittest.TestCase):
    def test_control_expectation(self):
        try:
            import numpy as np

            import align48_fit as fit
        except ModuleNotFoundError as e:
            if e.name not in ("numpy", "scipy"):
                raise
            self.skipTest("Research dependencies unavailable.")
        from itertools import combinations

        y = np.array([4.0, 5.0, 0.0, 0.0, 3.0, 7.0])
        samples = np.array(list(combinations(y, 3)))
        observed = np.sort(samples, axis=1).mean(0) - y.mean()
        np.testing.assert_allclose(fit.expected_ranks(y, 3, (0, 1, 2)), observed, atol=1e-12)
        for k in (24, 36):
            for change in (lambda a: a, lambda a: 12 - a):
                d = sample(k, change)
                x = np.array([[r["pairs_pct"][0] for r in d["prefix"]]])
                mask, f = fit.design(x, x[:, :k], np.array([True]), k)
                self.assertTrue(mask[0])
                sign = rule.direction(x[0])
                np.testing.assert_allclose(f[0], rule.features(x[0], x[0, :k], sign), atol=1e-12)
        y = np.arange(37.0) ** 2
        samples = np.array([np.delete(y, j) for j in range(len(y))])
        np.testing.assert_allclose(fit.control(samples, y), 0, atol=1e-9)

    def test_coverage_and_cost(self):
        for phase in ("check", "confirm"):
            rows = cli("--view", "cells", "--phase", phase)
            new = [r for r in rows if r["method"] == "align48"]
            before = [r for r in rows if r["method"] == "selective48"]
            for a, b in zip(new, before, strict=True):
                for field in (
                    "scenario",
                    "target",
                    "kind",
                    "stop",
                    "trials",
                    "hits",
                    "width_pp",
                    "supported",
                ):
                    self.assertEqual(a[field], b[field])
                if a["supported"]:
                    self.assertGreaterEqual(a["coverage_pct"], 95)
                if a["active"]:
                    self.assertTrue(a["scenario"].startswith("auth_0.50"))
                    self.assertEqual(a["target"], 0.2)
                    self.assertIn(a["stop"], ("all", 24, 36))
            self.assertEqual(sum(r["supported"] and r["stop"] != "all" for r in new), 55)
            self.assertEqual(sum(r["stop"] == "all" for r in new), 48)
            row = cli("--phase", phase, "--method", "align48")[0]
            self.assertEqual(row["pass95"], 55)
            self.assertGreaterEqual(row["simultaneous_min_pct"], 95)
        invoices = cli("--view", "cost")
        self.assertEqual(max(r["peak"] for r in invoices), 48)
        self.assertTrue(all(r["added_boards"] == r["added_records"] == 0 for r in invoices))
        self.assertEqual(sum(r["cells"] for r in cli("--view", "history")), 3552)
        self.assertEqual(max(r["peak"] for r in cli("--view", "bills", "--method", "align48")), 36)
        self.assertTrue(all(r["stop"] in ("all", 24) for r in cli("--view", "m3")))

    def test_samples_and_point_errors(self):
        rows = cli("--view", "precision", "--phase", "pooled")
        old = [r for r in rows if r["method"] == "selective48"]
        new = [r for r in rows if r["method"] == "align48"]
        self.assertEqual(len(new), 6)
        for a, b in zip(new, old, strict=True):
            self.assertEqual(a["stop"], b["stop"])
            self.assertEqual(a["scenario"], b["scenario"])
            self.assertLess(a["rmse_pp"], b["rmse_pp"])
            self.assertEqual(a["hits"], b["hits"])
            if a["stop"] == "all":
                self.assertEqual(a["trials"], 400000)
            if a["stop"] == 36:
                self.assertEqual(a["trials"], 6000)
        for r in cli("--view", "natural"):
            self.assertEqual(r["n24"] + r["n36"] + r["n48"], r["trials"])
            self.assertAlmostEqual(sum(r[f"from{k}_pp"] for k in (24, 36, 48)), r["bias_pp"])
        for phase in ("check", "confirm"):
            r = cli("--view", "transfer", "--kind", "conditional", "--phase", phase)
            a = [v for v in r if v["method"] == "align48"]
            b = [v for v in r if v["method"] == "selective48"]
            self.assertEqual(len(a), 10)
            self.assertTrue(
                all(x["rmse_pp"] < y["rmse_pp"] and x["hits"] == y["hits"] for x, y in zip(a, b, strict=True))
            )
        pairs = cli("--view", "pairs")
        self.assertEqual(len(pairs), 6)
        self.assertEqual(sum(row["supported_gain"] for row in pairs), 4)
        self.assertTrue(all(r["mse_lo"] > 0 for r in pairs))
        held = cli("--view", "holdout", "--phase", "confirm", "--stop", "36")
        for i in (0, 3):
            joint, other = held[i + 1 : i + 3]
            self.assertEqual(joint["active"], other["active"])
            self.assertGreater(other["clipped"], joint["clipped"])
        self.assertTrue(any(r["active"] for r in cli("--first", "--view", "cells", "--scenario", "expand")))


if __name__ == "__main__":
    unittest.main()
