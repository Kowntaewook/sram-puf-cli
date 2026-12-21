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
