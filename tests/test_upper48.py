"""Upper-tail alerts depend only on observed values. Full scores are evaluation labels."""

import csv
import json
import math
import subprocess
import sys
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from statistics import NormalDist

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from test_blend48 import measured

import blend48 as prior
import flex48
import upper48 as rule

try:
    import numpy as np
except ImportError:
    np = None


class Live(unittest.TestCase):
    def test_thresholds(self):
        def check(r=0.79, z2=1.5, median=0.21, eligible=True):
            return rule.factors(51, 24, 24, r, 0.2, 2, z2, median, eligible)

        self.assertTrue(check()[0])
        for flag, *_ in (check(0.8), check(z2=1.51), check(median=0.2), check(eligible=False)):
            self.assertFalse(flag)
        self.assertAlmostEqual(check()[3], 0.2 * (1 - 21 / 48) ** 2)
        self.assertAlmostEqual(check(median=0.09)[2], 0.8)

    def test_fallback_zero_invalid(self):
        for sizes in ([5], [154], [20, 31], [1, 10, 40], [16, 16, 16]):
            rows = measured(sizes, 28, 0.2, [1, 2, 14])
            out = rule.estimate(sizes, 0.2, 28, rows)
            self.assertIsNone(out["upper_alert"])
            self.assertEqual(out["blend_width_pp"], out["width_pp"])
            rows[0]["board"] = 0
            with self.assertRaises(ValueError):
                rule.estimate(sizes, 0.2, 28, rows)
        rows = measured([17] * 3, 28, 0.2, [1] * 3)
        for row in rows:
            row["pairs_pct"] = [1] * len(row["pairs_pct"])
        out = rule.estimate([17] * 3, 0.2, 28, rows)
        self.assertEqual(out["status"], "unresolved")
        self.assertIsNone(out["upper_alert"])
        self.assertIsNone(out["width_pp"])

    def test_offline(self):
        rows = measured([17] * 3, 42, 0.3, [1, 2, 3])
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/upper48.py"),
            "--sizes",
            "17",
            "17",
            "17",
            "--seed",
            "42",
            "--target",
            "0.3",
            "--input",
            "-",
        ]
        result = json.loads(subprocess.check_output(cmd, input=json.dumps(rows).encode()))
        self.assertEqual(result, rule.estimate([17] * 3, 0.3, 42, rows))

    def test_translation_without_clipping(self):
        sizes = [12, 7, 10, 22, 6]
        rows = measured(sizes, 32, 0.4, [2, 3, 3])
        before = rule.estimate(sizes, 0.4, 32, rows)
        for row in rows:
            row["pairs_pct"] = [x + 10 for x in row["pairs_pct"]]
        after = rule.estimate(sizes, 0.4, 32, rows)
        self.assertEqual(before["upper_alert"], after["upper_alert"])
        self.assertAlmostEqual(before["width_pp"], after["width_pp"])


@unittest.skipIf(np is None, "Vector replay requires NumPy")
class Paired(unittest.TestCase):
    def test_census_controls(self):
        import upper48_design as design

        rng = np.random.default_rng(0)
        f = design.Survey(rng.uniform(1, 6, (48, 36)), [16] * 3)
        bank, e = design.draw(f, np.arange(100), 24, 48, rng, True)
        for m in ("no_alert", "equal_width", "upper48"):
            np.testing.assert_array_equal(bank["blend48"], bank[m])
        self.assertEqual(design.observed_counts(bank, e, f.truth, 3)["eligible"], 0)

    def test_live_vs_vector(self):
        import upper48_design as design

        flags = set()
        for sizes in ([51], [17] * 3, [12, 7, 10, 22, 6], [1, 15, 35]):
            for t in rule.PREFIX:
                for values in ([3, 3, 3], [1, 1 + 5.5 * t, 1 + 11 * t], [1, 1, 14]):
                    rows = measured(sizes, 31, t, values)
                    b, n = len(rows), rule.PREFIX[t]
                    if values[0] == 3 and len(sizes) > 2:
                        for i, row in enumerate(rows[3:]):
                            row["pairs_pct"] = [0.1 if i % 4 == 0 else 3.0 + i / 100] * len(row["pairs_pct"])
                    live = rule.estimate(sizes, t, 31, rows)
                    flags.add(live["upper_alert"])
                    prev = prior.estimate(sizes, t, 31, rows)
                    for field in ("estimate_pct", "records", "stop", "boards"):
                        self.assertEqual(prev[field], live[field])
                    data = np.zeros((sum(sizes), 36))
                    ids = np.array([[r["board"] - 1 for r in rows[:3]]])
                    data[ids[0]] = np.array(values)[:, None]
                    groups = np.array([[r["group"] for r in rows[3:]]])
                    scores, noise = zip(*(flex48.observe(row) for row in rows[3:]))
                    for fill in (0.0, 99.0):
                        data[np.setdiff1d(np.arange(sum(sizes)), ids[0])] = fill
                        survey = design.Survey(data, sizes)
                        left = np.array([sizes]) - np.bincount(survey.labels[ids[0]], minlength=len(sizes))
                        q = np.array([flex48.allocation(left[0].tolist(), b)])
                        args = survey.calculate(
                            ids,
                            groups,
                            (left / np.maximum(q, 1))[0, groups],
                            left,
                            q,
                            np.array([scores]),
                            np.array([noise]),
                            n,
                            b,
                        )
                        bank, ok, flag = design.predict(survey, args, n, b, True)
                        self.assertEqual(bool(flag[0]) if ok[0] else None, live["upper_alert"])
                        np.testing.assert_allclose(
                            bank["upper48"][:, 0],
                            [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                            rtol=0,
                            atol=1e-11,
                        )
        self.assertEqual(flags, {None, True, False})

    def test_asymmetric_and_equal_length_clipped(self):
        import upper48_design as design

        rng = np.random.default_rng(3)
        data = rng.uniform(0, 0.05, (60, 36))
        data[:4] += 50
        for values in (data, 100 - data):
            survey = design.Survey(values, [20, 20, 20])
            bank, _ = design.draw(survey, np.arange(1500), 24, 24, rng, True)
            _, lo, hi = bank["upper48"]
            _, a, b = bank["equal_width"]
            np.testing.assert_allclose(hi - lo, b - a, rtol=0, atol=1e-12)
            self.assertTrue(((lo >= 0) & (hi <= 100)).all())
            self.assertTrue(((lo == 0) | (hi == 100)).any())


class Tables(unittest.TestCase):
    def test_prior_and_validation(self):
        def k(r):
            return tuple(r[x] for x in ("panel", "source", "repeat", "scenario", "target", "group", "stop"))

        original = {k(r): r for r in prior.read("cells") if r["method"] == "blend48"}
        pairs = defaultdict(dict)
        with (rule.OUT / "cells.csv").open() as f:
            for r in csv.DictReader(f):
                if r["method"] == "blend48" and r["repeat"] != "5":
                    self.assertEqual(original.pop(k(r)), r)
                if r["supported"] == "0":
                    self.assertEqual((r["status"], r["trials"], r["coverage_pct"]), ("unreachable", "", ""))
                    continue
                pairs[k(r)][r["method"]] = r
                if r["repeat"] == "5":
                    windows = {"m3": 2, "mix66": 1}.get(r["source"], 74)
                    conditional = r["group"] != "natural"
                    self.assertEqual(
                        int(r["family"]), windows * (23 if conditional else 4 if r["target"] else 1)
                    )
                    self.assertEqual(int(r["trials"]), 40000 if conditional else 20000)
                if r["method"] == "upper48":
                    n, hits, family = map(int, (r["trials"], r["hits"], r["family"]))
                    z = NormalDist().inv_cdf(1 - 0.05 / family)
                    p = hits / n
                    low = (p + z * z / (2 * n) - z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n)) / (
                        1 + z * z / n
                    )
                    self.assertAlmostEqual(100 * p, float(r["coverage_pct"]))
                    self.assertAlmostEqual(100 * low, float(r["low_pct"]))
        self.assertFalse(original)
        self.assertEqual(len(pairs), 15305 + 4181)
        views = Counter()
        for bank in pairs.values():
            a, b = bank["blend48"], bank["upper48"]
            for field in (
                "abs_bias_pp",
                "rmse_pp",
                "bias_pp",
                "ordinary",
                "trials",
                "pilot_triples",
                "status",
                "truth_pct",
            ):
                self.assertEqual(a[field], b[field])
            if "equal_width" in bank:
                self.assertAlmostEqual(
                    float(b["width_pp"]), float(bank["equal_width"]["width_pp"]), places=11
                )
            if b["repeat"] == "5":
                views[b["group"]] += 1
            if b["source"] in ("m3", "scum", "lpopi"):
                for field in ("hits", "width_pp", "low_pct"):
                    self.assertEqual(a[field], b[field])
        self.assertEqual(views, {"natural": 752, "stops": 1789, "paid": 1640})

    def test_billing(self):
        runs = defaultdict(set)
        for r in rule.read("cost"):
            self.assertLessEqual(int(r["peak"]), 48)
            self.assertEqual(r["trials"], "20000")
            if r["target"]:
                n = rule.PREFIX[float(r["target"])]
                self.assertAlmostEqual(float(r["records"]), 9 * n + 3 * (float(r["boards"]) - n))
            k = tuple(r[x] for x in ("panel", "source", "repeat", "scenario", "target"))
            runs[k].add(tuple(v for x, v in r.items() if x != "method"))
        self.assertEqual(len(runs), 3512)
        self.assertTrue(all(len(x) == 1 for x in runs.values()))

    def test_previous_cases(self):
        events = rule.read("events")
        self.assertEqual(len(events), 8)
        self.assertTrue(all(float(r["past_upper48_low_pct"]) >= 95 for r in events))
        problem = sorted((r for r in events if r["prior_six"] == "0"), key=lambda r: r["scenario"])
        self.assertEqual([r["scenario"] for r in problem], ["new_39", "new_40"])
        self.assertEqual([int(r["required"]) - int(r["blend48_hits"]) for r in problem], [7, 25])
        rows = [r for r in rule.read("diagnosis") if r["boards"] == "24"]
        self.assertEqual(len(rows), 2)
        self.assertEqual(sum(int(r["old_upper_no_top"]) for r in rows), 422)
        self.assertEqual(sum(int(r["old_upper_misses"]) for r in rows), 422)
        for r in events:
            self.assertEqual(int(r["required"]), 5764)

    def test_width_cohort_and_controls(self):
        full = next(r for r in rule.read("widths") if r["group"] == "all" and r["cohort"] == "wider")
        self.assertEqual((full["rows"], full["legacy51"]), ("2240", "2240"))
        self.assertEqual(int(full["no_guard_above_radius"]), 0)
        self.assertLess(float(full["upper48_width_pp"]), float(full["radius48_width_pp"]))

    def test_published_coverage_and_nonregression(self):
        for r in rule.read("changes"):
            self.assertEqual(int(r["wider"]), 0)
            self.assertEqual(int(r["missed"]), 0)
            self.assertEqual(int(r["lower_missed"]), 0)
            self.assertLessEqual(float(r["excess_pp"]), float(r["old_excess_pp"]))
        for r in rule.read("overall"):
            if r["method"] == "upper48":
                self.assertEqual(r["supported"], r["lower95"])
                self.assertEqual(r["supported"], r["pass95"])

    def test_detection_denominators(self):
        rows = [r for r in rule.read("signals") if r["repeat"] == "5" and r["group"] == "paid"]
        macro = next(r for r in rule.read("detector") if r["source"] == "all" and r["boards"] == "all")
        self.assertEqual(len(rows), 1632)
        for k in (
            "trials",
            "eligible",
            "alerts",
            "true_alerts",
            "sparse",
            "old_upper_misses",
            "upper_alerts",
            "rescued",
            "lost",
        ):
            self.assertEqual(int(macro[k]), sum(int(r[k]) for r in rows))
        self.assertEqual(int(macro["trials"]), 1632 * 40000)
        for field, numer, denom in (
            ("precision_pct", "true_alerts", "alerts"),
            ("recall_pct", "true_alerts", "sparse"),
            ("upper_miss_recall_pct", "upper_alerts", "old_upper_misses"),
        ):
            self.assertAlmostEqual(float(macro[field]), 100 * int(macro[numer]) / int(macro[denom]))


if __name__ == "__main__":
    unittest.main()
