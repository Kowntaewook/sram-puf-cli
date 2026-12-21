"""Measured-count decisions, matched transitions, and coverage with the frozen assignments."""

import csv
import json
import subprocess
import sys
import unittest
from collections import Counter
from pathlib import Path
from statistics import NormalDist, fmean

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from test_blend48 import measured

import flex48
import gate48 as rule
import upper48 as prior

try:
    import numpy as np
except ImportError:
    np = None


def enrich(rows):
    for i, row in enumerate(rows[3:]):
        row["pairs_pct"] = [1.0 if row["group"] == 0 else 5.0 + i / 100] * len(row["pairs_pct"])


class Live(unittest.TestCase):
    def test_cut_thresholds(self):
        for b in (24, 30, 36, 48):
            self.assertEqual(rule.adjustments(b, 0.1, False), (False, 0.05, 0.10 if b <= 30 else 0.0))
            self.assertEqual(rule.adjustments(b, 0.099, False), (False, 0.0, 0.1875))
            self.assertEqual(rule.adjustments(b, 0.099, False, False), (False, 0.0, 0.0))
            self.assertEqual(rule.adjustments(b, 0.21, True), (b < 48, 0.0, 0.0))

    def test_paid_count_and_raw_veto(self):
        for target, low, boards in (
            (0.2, 1.0, 48),
            (0.2, 5.0, 36),
            (0.3, 5.0, 30),
            (0.4, 5.0, 24),
            (0.4, 1.0, 36),
        ):
            rows = measured([17] * 3, 31, target, [5.0, 5.0, low])
            enrich(rows)
            live = rule.estimate([17] * 3, target, 31, rows)
            old = prior.estimate([17] * 3, target, 31, rows)
            self.assertTrue(old["upper_alert"])
            self.assertTrue(live["raw_alert"])
            self.assertEqual(live["boards"], boards)
            self.assertEqual(live["alert_enabled"], boards < 48)
            self.assertEqual(live["upper_alert"], boards < 48)
            self.assertEqual((live["lower_cut"], live["upper_cut"]), (0.0, 0.0))
            if boards == 48:
                self.assertLess(live["lower_pct"], old["lower_pct"])
                self.assertLess(live["upper_pct"], old["upper_pct"])
            else:
                self.assertEqual(live["width_pp"], old["width_pp"])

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
            str(ROOT / "src/gate48.py"),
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
        import gate48_design as design

        rng = np.random.default_rng(0)
        f = design.Survey(rng.uniform(1, 6, (48, 36)), [16] * 3)
        bank, e = design.draw(f, np.arange(100), 24, 48, rng, True)
        for m in ("no_alert", "gate_only", "cuts_only", "upper48"):
            np.testing.assert_array_equal(bank["gate48"], bank[m])
        self.assertEqual(design.observed_counts(bank, e, f.truth, 3)["eligible"], 0)

    def test_live_vs_vector(self):
        import gate48_design as design

        flags = set()
        for sizes in ([51], [17] * 3, [12, 7, 10, 22, 6], [1, 15, 35]):
            for t in rule.PREFIX:
                for values in ([3, 3, 3], [1, 1 + 5.5 * t, 1 + 11 * t], [1, 1, 14]):
                    rows = measured(sizes, 31, t, values)
                    b, n = len(rows), rule.PREFIX[t]
                    if len(sizes) > 2 and sizes[0] == 17:
                        enrich(rows)
                    elif values[0] == 3 and len(sizes) > 2:
                        for i, row in enumerate(rows[3:]):
                            row["pairs_pct"] = [0.1 if i % 4 == 0 else 3.0 + i / 100] * len(row["pairs_pct"])
                    live = rule.estimate(sizes, t, 31, rows)
                    flags.add(live["upper_alert"])
                    prev = prior.estimate(sizes, t, 31, rows)
                    self.assertEqual(live["upper48_width_pp"], prev["width_pp"])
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
                        bank, ok, raw, flag = design.predict(survey, args, n, b, True)
                        self.assertEqual(bool(raw[0]) if ok[0] else None, live["raw_alert"])
                        self.assertEqual(bool(flag[0]) if ok[0] else None, live["upper_alert"])
                        np.testing.assert_allclose(
                            bank["gate48"][:, 0],
                            [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                            rtol=0,
                            atol=1e-11,
                        )
        self.assertEqual(flags, {None, True, False})

    def test_clipped_margins_and_controls(self):
        import gate48_design as design

        rng = np.random.default_rng(23)
        data = rng.uniform(0, 0.05, (60, 36))
        data[:4] += 50
        for values in (data, 100 - data):
            survey = design.Survey(values, [20] * 3)
            for b in (24, 30, 36, 48):
                bank, evidence = design.draw(survey, np.arange(1500), min(b, 30), b, rng, True)
                np.testing.assert_array_equal(bank["gate_only"], bank["no_alert" if b == 48 else "upper48"])
                if b < 48:
                    np.testing.assert_array_equal(bank["cuts_only"], bank["gate48"])
                _, raw, applied, _ = evidence
                np.testing.assert_array_equal(applied, raw * (b < 48))
                point, lo, hi = bank["gate48"]
                self.assertTrue(((lo >= 0) & (hi <= 100) & (lo <= point) & (point <= hi)).all())
                self.assertTrue((lo >= bank["gate_only"][1]).all())
                self.assertTrue((hi <= bank["gate_only"][2]).all())

    def test_exact_support(self):
        from gate48_support import sparse_probability

        self.assertAlmostEqual(sparse_probability(3, (4, 3), (2, 1), (2, 1)), (1 + 4 * 2 / 3) / 6)
        self.assertAlmostEqual(sparse_probability(3, (4, 3), (2, 1), (1, 1)), 0.5 * 2 / 3)
        self.assertEqual(sparse_probability(3, (5, 6), (4, 5), (0, 3)), 0)
        self.assertEqual(sparse_probability(3, (5, 6), (4, 5), (0, 1)), 0)


class Reports(unittest.TestCase):
    def test_replayed_cost_and_point_errors(self):
        def match(view, fields):
            past = {
                (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop")): r
                for r in prior.read(view)
                if r["method"] == "upper48"
            }
            seen = {}
            for r in rule.read(view):
                k = (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop"))
                if r["method"] == "upper48" and r["repeat"] != "6":
                    self.assertEqual(past.pop(k), r)
                if view == "cost":
                    self.assertLessEqual(int(r["peak"]), 48)
                value = tuple(r[f] for f in fields)
                self.assertEqual(seen.setdefault(k, value), value)
            self.assertFalse(past)
            return len(seen)

        self.assertEqual(
            match("cost", ("boards", "records", "stop24", "stop36", "stop48", "peak", "trials")), 4264
        )
        self.assertEqual(
            match(
                "cells",
                ("truth_pct", "status", "supported", "trials", "rmse_pp", "bias_pp", "abs_bias_pp", "family"),
            ),
            23975,
        )

    def test_fresh_design(self):
        cells = [
            r
            for r in rule.read("cells")
            if r["repeat"] == "6" and r["method"] == "gate48" and r["supported"] == "1"
        ]
        self.assertEqual(Counter(r["group"] for r in cells), {"paid": 1640, "stops": 1789, "natural": 752})
        for row in cells:
            self.assertEqual(int(row["trials"]), 20000 if row["group"] == "natural" else 40000)
            self.assertGreaterEqual(float(row["coverage_pct"]), 95.0)
            self.assertAlmostEqual(float(row["coverage_pct"]), 100 * int(row["hits"]) / int(row["trials"]))
            windows = {"m3": 2, "mix66": 1}.get(row["source"], 74)
            family = windows * (23 if row["group"] != "natural" else 4 if row["target"] else 1)
            self.assertEqual(int(row["family"]), family)
            # Independently invert the one-sided score statistic at the reported lower endpoint.
            p = float(row["low_pct"]) / 100.0
            z = (int(row["hits"]) - int(row["trials"]) * p) / (int(row["trials"]) * p * (1 - p)) ** 0.5
            self.assertAlmostEqual(z, NormalDist().inv_cdf(1 - 0.05 / family))
        changes = [
            r
            for r in rule.read("changes")
            if r["repeat"] == "6" and r["source"] == "mixed" and r["group"] == "paid" and r["stop"] == "all"
        ]
        self.assertEqual(len(changes), 1)
        row = changes[0]
        self.assertEqual(int(row["cells"]), 1632)
        self.assertLess(float(row["width_pp"]), float(row["old_width_pp"]))
        self.assertLess(float(row["excess_pp"]), float(row["old_excess_pp"]))

    def test_suppressed_events_stay_in_denominator(self):
        results = {(r["repeat"], r["boards"]): r for r in rule.read("detector") if r["source"] == "all"}
        for rep in ("5", "6"):
            prior48 = results[rep, "48"]
            self.assertEqual(prior48["applied_precision_pct"], "")
            self.assertEqual(float(prior48["applied_recall_pct"]), 0)
            self.assertEqual(int(prior48["applied"]), 0)
            all_rows = results[rep, "all"]
            self.assertEqual(int(all_rows["trials"]), 1632 * 40000)
            self.assertEqual(
                int(all_rows["raw_true"]) - int(prior48["raw_true"]), int(all_rows["applied_true"])
            )
            self.assertAlmostEqual(
                float(all_rows["applied_recall_pct"]),
                100 * int(all_rows["applied_true"]) / int(all_rows["sparse"]),
            )
        old = results["5", "48"]
        for name, value in {
            "raw": 4526676,
            "raw_true": 264812,
            "sparse": 517118,
            "restored": 6984,
            "forgone": 2508,
            "positive": 354,
            "negative": 133,
            "tied": 105,
        }.items():
            self.assertEqual(int(old[name]), value)
        self.assertEqual(int(old["lost"]), int(old["cut_low"]) + int(old["cut_high"]) + 2508)

    def test_paired_precision(self):
        rows = [r for r in rule.read("signals") if r["repeat"] == "6"]
        self.assertEqual(len(rows), 1632)
        n = 40000
        var = 0.0
        for r in rows:
            plus, minus = int(r["gained"]), int(r["lost"])
            delta = (plus - minus) / n
            var += (plus * (1 - delta) ** 2 + minus * (-1 - delta) ** 2 + (n - plus - minus) * delta**2) / (
                n * (n - 1)
            )
        total = next(
            r for r in rule.read("detector") if r["repeat"] == "6" and r["source"] == r["boards"] == "all"
        )
        self.assertAlmostEqual(float(total["paired_mcse_pp"]), 100 * var**0.5 / len(rows))
        raw = json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    "-BS",
                    str(ROOT / "src/gate48.py"),
                    "--view",
                    "detector",
                    "--source",
                    "all",
                    "--boards",
                    "48",
                    "--repeat",
                    "6",
                    "--format",
                    "json",
                ]
            )
        )
        self.assertEqual(len(raw), 1)
        self.assertIsNone(raw[0]["applied_precision_pct"])

    def test_reported_exceptions(self):
        with (rule.OUT / "tradeoffs.csv").open() as handle:
            rows = {
                r["change"]: r for r in csv.DictReader(handle) if r["source"] == "all" and r["repeat"] == "6"
            }
        self.assertEqual(int(rows["wider"]["cells"]), 160)
        self.assertEqual(int(rows["narrower"]["cells"]), 432)
        for r in rows.values():
            self.assertAlmostEqual(
                float(r["gate48_width_pp"]) - float(r["gate_only_width_pp"]),
                float(r["cuts_only_width_pp"]) - float(r["upper48_width_pp"]),
            )
        for r in rule.read("summary"):
            if r["method"] == "gate48":
                self.assertEqual((r["missed"], r["lower_missed"]), ("0", "0"))

    def test_support_and_cohorts(self):
        support = rule.read("support")
        self.assertEqual(len(support), 592)
        self.assertEqual(
            {r["max_omissions_by_group"] for r in support if r["source"] == "legacy51"}, {"1 0 1 1"}
        )
        self.assertEqual(sum(float(r["exact_sparse_pct"]) for r in support if r["source"] == "legacy51"), 0.0)
        self.assertAlmostEqual(
            fmean(float(r["exact_sparse_pct"]) for r in support if r["source"] == "mix57"), 4.365672758
        )
        self.assertEqual(len(rule.read("events")), 8)
        self.assertEqual(sum(int(r["cells"]) for r in rule.read("widths") if r["group"] == "all"), 2240)


if __name__ == "__main__":
    unittest.main()
