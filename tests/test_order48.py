"""Source isolation, invoices, matched holdouts and support accounting."""

import json
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import center48
import order48 as rule


def cli(*args, data=None, ok=True):
    p = subprocess.run(
        [sys.executable, "-BS", "src/order48.py", "--format", "json", *args],
        cwd=ROOT,
        input=json.dumps(data) if data else None,
        capture_output=True,
        check=False,
        text=True,
    )
    if not ok:
        if p.returncode != 2:
            raise AssertionError(p.stdout[:100])
        return p.stderr
    if p.returncode:
        raise AssertionError(p.stderr)
    return json.loads(p.stdout)


def sample(stop):
    scores = [3 + j * 0.04 for j in range(36)]
    scores[1] = 3.001
    if stop == 36:
        scores[7] = 8.7
    rows = [
        {"pairs_pct": [v] * 36, "mismatches": 0, "triple": s["triple"]}
        for v, s in zip(scores, center48.plan(345, 0.2, 43)[:36], strict=True)
    ]
    return {"prefix": rows, "continuation_pct": []}


class Live(unittest.TestCase):
    def test_external_fit_only(self):
        self.assertIn("--fit", cli("--input", "-", "--scope", "external", ok=False))
        self.assertIn("--fit", cli("--scope", "xmc", "--input", "-", "--fit", "late", ok=False))
        self.assertIn("--fit", cli("--schedule", "--fit", "early", ok=False))
        for k in (24, 36):
            d = sample(k)
            before = rule.prior.prior.calculate(d, 345, 0.2, k)
            for scheme in rule.SCHEMES:
                row = cli(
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
                    scheme,
                    data=d,
                )[0]
                self.assertTrue(row["adjusted"])
                self.assertEqual(row["point_boards"], 36 if k == 24 else 35)
                self.assertEqual((row["union_boards"], row["records"]), (36, 324))
                for key in ("lower_pct", "upper_pct", "width_pp"):
                    self.assertEqual(row[key], before[key])
                self.assertLessEqual(row["lower_pct"], row["verification_pct"])
                self.assertGreaterEqual(row["upper_pct"], row["verification_pct"])
                with self.assertRaises(ValueError):
                    rule.calculate(d, 345, 0.2, 60 - k, scheme=scheme)

    def test_no_joint_coefficients(self):
        for k in (24, 36):
            data = sample(k)
            with patch.object(rule.prior, "weights", side_effect=AssertionError("Joint fit used")):
                a = rule.calculate(data, 345, 0.2, k, scheme="early")
                for item in data["prefix"]:
                    item["pairs_pct"] = [12 - v for v in item["pairs_pct"]]
                b = rule.calculate(data, 345, 0.2, k, scheme="early")
                self.assertAlmostEqual(12 - a["verification_pct"], b["verification_pct"], places=10)
        with self.assertRaises(ValueError):
            rule.calculate(sample(24), 345, 0.2, 24, scheme="both")

    def test_weights_and_orientation(self):
        for scheme in rule.SCHEMES:
            for n in (34, 35, 36):
                for variant in ("means_only", "order48"):
                    w = rule.weights(scheme, n, variant)
                    self.assertAlmostEqual(sum(w), 1, places=11)
        x = [[0.2, 0.6], [0.1, 0.9], [0.5, 0.8]]
        a = rule.ranks(x, 1)
        b = rule.ranks([[2 - v for v in row] for row in x], -1)
        for left, right in zip(a, b, strict=True):
            self.assertAlmostEqual(left + right, 2)
        d = sample(24)
        for row in d["prefix"]:
            row["pairs_pct"] = [0.0] * 36
        self.assertFalse(rule.calculate(d, 345, 0.2, 24, scheme="late")["adjusted"])


class Matched(unittest.TestCase):
    def test_price_and_support(self):
        rows = cli("--view", "cells")
        for phase, count in (("check", 55), ("confirm", 50), ("shifted", 4)):

            def take(m, phase=phase):
                return [r for r in rows if r["method"] == m and r["phase"] == phase]

            self.assertEqual(sum(r["stop"] != "all" and r["supported"] for r in take("order48")), count)
            for old, new in zip(take("single"), take("order48"), strict=True):
                for k in ("scenario", "scheme", "target", "stop", "kind", "trials", "hits", "width_pp"):
                    self.assertEqual(old[k], new[k])
                if new["supported"]:
                    self.assertGreaterEqual(new["coverage_pct"], 95)
                    for k in ("rmse_pp", "abs_bias_pp"):
                        self.assertLessEqual(new[k], old[k] + 1e-12)
        extra = cli("--view", "supplement", "--method", "order48")
        self.assertEqual(len(extra), 5)
        self.assertTrue(all(r["trials"] == 3000 and r["coverage_pct"] >= 95 for r in extra))
        self.assertEqual(
            {(r["scenario"], r["target"], r["stop"]) for r in extra},
            {
                (r["scenario"], r["target"], r["stop"])
                for r in rows
                if r["phase"] == "confirm" and r["trials"] == 2990
            },
        )
        for p in ("completed", "check"):
            row = cli("--phase", p, "--method", "order48")[0]
            self.assertEqual((row["cells"], row["pass95"]), (55, 55))
            self.assertGreaterEqual(row["simultaneous_min_pct"], 95)
        invoices = cli("--view", "cost")
        self.assertEqual(max(r["peak"] for r in invoices), 48)
        self.assertTrue(all(r["added_boards"] == r["added_records"] == 0 for r in invoices))

    def test_disjoint(self):
        expected = {
            "auth_0.50": "late",
            "auth_0.50_later": "early",
            "records_01_09": "late",
            "records_12_20": "early",
        }
        pairs = cli("--view", "paired")
        self.assertEqual(len(pairs), 12)
        for r in pairs:
            self.assertEqual(r["scheme"], expected[r["scenario"]])
            self.assertTrue(r["supported_gain"])
            if r["stop"] in (36, "all"):
                n = 3000 if r["stop"] == 36 else 20000
                self.assertEqual(r["trials"], n * (2 if r["phase"] == "pooled" else 1))
        for row in cli("--view", "diagnosis"):
            cols = (
                "mean",
                "r1",
                "r31",
                "r34",
                "r35",
                "r36",
                "triple_high",
                "mismatch",
                "fallback",
                "clipping",
            )
            self.assertAlmostEqual(row["bias_pp"], sum(row[k + "_pp"] for k in cols), places=11)
        rows = cli("--view", "precision", "--phase", "pooled", "--stop", "36")
        joint = [r["rmse_pp"] for r in rows if r["method"] == "joint"]
        our = [r["rmse_pp"] for r in rows if r["method"] == "order48"]
        self.assertEqual(len(our), 2)
        self.assertTrue(all(a < b for a, b in zip(joint, our, strict=True)))

    def test_fit_source_isolation(self):
        try:
            import numpy as np

            import order48_fit as fit
        except ModuleNotFoundError as e:
            if e.name not in ("numpy", "scipy"):
                raise
            self.skipTest("Research dependencies unavailable.")
        a, b, c = [np.random.default_rng(k).uniform(0, 10, (345, 36)) for k in (12, 22, 32)]

        def small(total, seed, count):
            ids = np.stack([np.random.default_rng(seed + i).permutation(total)[:48] for i in range(256)])
            return ids, None

        with patch.object(fit.base.prev, "draw", side_effect=small):
            before = fit.fit((a, b))
            after = fit.fit((a, c))
        for scheme in rule.SCHEMES:
            v = [r for r in before if r["scheme"] == scheme]
            u = [r for r in after if r["scheme"] == scheme]
            self.assertEqual(v == u, scheme == "early")
        from itertools import combinations

        y = np.array([5.0, 1.0, 2.0, 1.0, 3.0, 4.0])
        actual = np.sort(np.array(list(combinations(y, 3))), axis=1).mean(0) - y.mean()
        np.testing.assert_allclose(actual, fit.align.expected_ranks(y, 3, range(3)), atol=1e-12)


if __name__ == "__main__":
    unittest.main()
