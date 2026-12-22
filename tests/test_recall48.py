"""End-to-end measurements, numerical boundaries and paired replay checks."""

import json
import math
import subprocess
import sys
import unittest
from collections import Counter
from pathlib import Path
from statistics import NormalDist

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from test_blend48 import measured
from test_gate48 import enrich

import duet48 as previous
import flex48
import recall48 as rule

try:
    import numpy as np
except ImportError:
    np = None

SIZES = [12, 7, 10, 22, 6]


def thin():
    rows = measured(SIZES, 3, 0.3, [5, 9, 5])
    for row in rows[3:]:
        g = row["group"]
        value = 1.0 + row["board"] % 6 if g == 3 else 10.0 if g == 4 else 6.3
        row["pairs_pct"] = [value] * len(row["pairs_pct"])
    return SIZES, 3, 0.3, rows


class Live(unittest.TestCase):
    def test_branches(self):
        for delta in (0.0, -5e-15, 5e-15):
            self.assertEqual(
                rule.policy(False, 2, -0.95 + delta, 0.40 + delta, 0.10 + delta, 0.70 + delta, 0.2),
                (True, False, 0.2, 0.0),
            )
        for center, second, expected in [(-0.96, 0.6, True), (-0.8, 0.39, True), (-0.8, 0.5, False)]:
            self.assertEqual(
                rule.policy(False, 2, center, second, 0.1, 0.69, 0.0), (True, expected, 0.32, 0.0)
            )
            self.assertEqual(rule.policy(True, 1, center, second, 0.1, 0.69, 0.0), (False, False, 0.32, 0.0))
        self.assertEqual(rule.policy(True, 3, -0.2, 2, -1, 0.3, 0.0), (True, True, 0.0, 0.35))
        self.assertEqual(rule.policy(True, 3, -1, 0, -1, 0.3, 0.0, False), (False, False, 0.0, 0.0))
        self.assertAlmostEqual(rule.policy(False, 2, 0, 0, 0.05, 0, 0)[3], 0.125)

    def test_new_signal_without_old_trigger(self):
        sizes, seed, t, rows = thin()
        out = rule.estimate(sizes, t, seed, rows)
        self.assertFalse(out["raw_alert"])
        self.assertTrue(out["upper_alert"])
        self.assertEqual(out["lower_cut"], 0.32)
        self.assertAlmostEqual(out["upper_margin_pp"], out["multiplier"] * out["se_pp"] * 1.05)
        self.assertGreater(out["tail_center_z"], -0.95)
        self.assertLess(out["tail_second_z"], 0.40)
        self.assertEqual(out["tail_missing"], 3)

    def test_schedule_and_input(self):
        sizes, seed, t, rows = thin()
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/recall48.py"),
            "--seed",
            str(seed),
            "--target",
            str(t),
            "--sizes",
            *map(str, sizes),
        ]
        plan = json.loads(subprocess.check_output([*cmd, "--schedule", "--pilot", "5", "9", "5"]))
        self.assertEqual(plan, [{k: v for k, v in row.items() if k != "pairs_pct"} for row in rows])
        actual = json.loads(subprocess.check_output([*cmd, "--input", "-"], input=json.dumps(rows).encode()))
        self.assertEqual(actual, rule.estimate(sizes, t, seed, rows))
        rows[-1]["pairs_pct"].pop()
        with self.assertRaises(ValueError):
            rule.estimate(sizes, t, seed, rows)

    def test_fallbacks_and_reserved_counts(self):
        for sizes in ([6], [154], [17] * 3, [1, 10, 40], [24, 33], [16] * 3):
            for t in rule.PREFIX:
                for pilots in ([1.0, 2.0, 14.0], [5.0, 5.0, 5.0]):
                    rows = measured(sizes, 31, t, pilots)
                    if sizes == [17] * 3:
                        enrich(rows)
                    old = previous.estimate(sizes, t, 31, rows)
                    new = rule.estimate(sizes, t, 31, rows)
                    for field in ("boards", "estimate_pct", "records", "status", "stop"):
                        self.assertEqual(new[field], old[field])
                    if old["boards"] < 48 or old["raw_alert"] is None:
                        self.assertEqual({k: new[k] for k in old}, old)
        rows = measured([17] * 3, 31, 0.2, [1.0] * 3)
        for r in rows:
            r["pairs_pct"] = [1.0] * len(r["pairs_pct"])
        self.assertEqual(rule.estimate([17] * 3, 0.2, 31, rows)["status"], "unresolved")


@unittest.skipIf(np is None, "Array checks require NumPy")
class Vector(unittest.TestCase):
    def compare(self, sizes, seed, t, rows):
        import recall48_design as design

        live = rule.estimate(sizes, t, seed, rows)
        b, n = len(rows), rule.PREFIX[t]
        full = np.array([[r["board"] - 1 for r in rows[:n]]])
        pilots = full[:, :3]
        groups = np.array([[r["group"] for r in rows[3:]]])
        scores, noise = zip(*(flex48.observe(row) for row in rows[3:]))
        for fill in (0.0, 99.0):
            # Change all unknown values, including unobserved pairs of short readings.
            data = np.full((sum(sizes), 36), fill)
            data[full[0]] = np.array([r["pairs_pct"] for r in rows[:n]])
            f = design.Survey(data, sizes)
            left = np.array([sizes]) - np.bincount(f.labels[pilots[0]], minlength=len(sizes))
            q = np.array([flex48.allocation(left[0].tolist(), b)])
            args = f.calculate(
                pilots,
                groups,
                (left / np.maximum(q, 1))[0, groups],
                left,
                q,
                np.array([scores]),
                np.array([noise]),
                n,
                b,
            )
            bank, info = design.predict(f, args, f.offsets[full], n, b, True)
            np.testing.assert_allclose(
                bank["recall48"][:, 0],
                [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                rtol=0,
                atol=1e-11,
            )
            self.assertEqual(bool(info[3][0]) if info[0][0] else None, live["upper_alert"])
            if live["tail_missing"] is not None:
                self.assertEqual(live["tail_missing"], args[1][0][0])
                self.assertAlmostEqual(live["tail_center_z"], args[1][1][0])
                self.assertAlmostEqual(live["tail_second_z"], args[1][2][0])
                for field, x in zip(
                    ("lower_cut", "upper_cut", "group_share", "record_peak", "median_z"),
                    info[4:9],
                    strict=True,
                ):
                    self.assertAlmostEqual(live[field], x[0])

    def test_live_vs_batch_on_threshold(self):
        self.compare(*thin())
        # The standardized median is exactly .10 before roundoff.
        x = math.sqrt(4.48)
        z = [-x - 0.1, x - 0.1, 1] + [-1] * 18 + [1] * 17 + [0.5, -0.5] * 4 + [0.1, 0.1]
        scores = [float(7.5 + 2.2 * k) for k in np.roll(z, 1)]
        rows = measured(SIZES, 13, 0.4, scores[:3])
        for row, score in zip(rows, scores, strict=True):
            row["pairs_pct"] = [score] * len(row["pairs_pct"])
        self.assertAlmostEqual(rule.estimate(SIZES, 0.4, 13, rows)["median_z"], 0.1)
        self.compare(SIZES, 13, 0.4, rows)

    def test_live_vs_batch(self):
        for sizes in ([51], [17] * 3, [12, 7, 10, 22, 6], [1, 15, 35]):
            for t in rule.PREFIX:
                for pilots in ([3.0, 3.0, 3.0], [1.0, 1.0 + 5.5 * t, 1.0 + 11 * t], [1.0, 1.0, 14.0]):
                    rows = measured(sizes, 31, t, pilots)
                    if sizes[0] == 17:
                        enrich(rows)
                    self.compare(sizes, 31, t, rows)

    def test_omission_probability(self):
        import recall48_design as design
        from recall48_tail import probability

        f = design.Survey(np.zeros((51, 36)), [17] * 3)
        ids = np.flatnonzero((f.pilots == [2, 18, 34]).all(1))
        self.assertEqual(len(ids), 1)
        # Each group has 16 nonpilots and leaves one unobserved.
        self.assertEqual(probability(f, [0, 1, 2], ids), 0)
        self.assertEqual(probability(f, [0, 1, 17], ids), 2 / 16**2)
        self.assertEqual(probability(f, [0, 17, 34], ids), 1 / 16**2)
        self.assertEqual(probability(f, [0, 17, 35], ids), 3 / 16**2 - 2 / 16**3)

    def test_controls_and_bounds(self):
        import recall48_design as design

        rng = np.random.default_rng(23)
        data = rng.uniform(0, 0.05, (60, 36))
        data[:4] += 50
        for sample in (data, 100 - data):
            survey = design.Survey(sample, [20] * 3)
            for b in (24, 30, 36, 48):
                bank, _info = design.draw(survey, np.arange(1000), min(b, 30), b, rng, True)
                if b < 48:
                    for name in ("recall48", "alert_only", "trim_only"):
                        np.testing.assert_array_equal(bank[name], bank["duet48"])
                point, lo, hi = bank["recall48"]
                self.assertTrue(((lo >= 0) & (hi <= 100) & (lo <= point) & (point <= hi)).all())
                np.testing.assert_array_equal(point, bank["duet48"][0])
                np.testing.assert_array_equal(lo, bank["trim_only"][1])
                np.testing.assert_array_equal(bank["alert_only"][1], bank["duet48"][1])


class Reports(unittest.TestCase):
    def test_replayed_cost_and_point_errors(self):
        def match(view, fields):
            past = {
                (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop")): r
                for r in previous.read(view)
                if r["method"] == "duet48" and r["repeat"] == "7"
            }
            seen = {}
            for r in rule.read(view):
                k = (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop"))
                if r["method"] == "duet48" and r["repeat"] == "7":
                    self.assertEqual(past.pop(k), r)
                if view == "cost":
                    self.assertLessEqual(int(r["peak"]), 48)
                value = tuple(r[f] for f in fields)
                self.assertEqual(seen.setdefault(k, value), value)
            self.assertFalse(past)
            return len(seen)

        self.assertEqual(
            match("cost", ("boards", "records", "stop24", "stop36", "stop48", "peak", "trials")), 1504
        )
        self.assertEqual(
            match(
                "cells",
                ("truth_pct", "status", "supported", "trials", "rmse_pp", "bias_pp", "abs_bias_pp", "family"),
            ),
            8450,
        )

    def test_fresh_design(self):
        cells = [
            r
            for r in rule.read("cells")
            if r["repeat"] == "8" and r["method"] == "recall48" and r["supported"] == "1"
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
            if r["repeat"] == "8" and r["source"] == "mixed" and r["group"] == "paid" and r["stop"] == "all"
        ]
        self.assertEqual(len(changes), 1)
        row = changes[0]
        self.assertEqual(int(row["cells"]), 1632)
        self.assertLess(float(row["width_pp"]), float(row["old_width_pp"]))
        self.assertLess(float(row["excess_pp"]), float(row["old_excess_pp"]))

    def test_history(self):
        def identity(row):
            return tuple(row[k] for k in ("source", "scenario", "target", "repeat", "group"))

        past = {
            identity(r): r
            for r in previous.read("cells")
            if int(r["repeat"]) <= 6
            and r["method"] == "duet48"
            and r["stop"] == "48"
            and r["supported"] == "1"
        }
        self.assertEqual(len(past), 6688)
        data = rule.read("guards")
        for r in data:
            original = past[identity(r)]
            if r["method"] == "duet48":
                self.assertEqual(r, original)
            for f in ("family", "rmse_pp", "trials", "status", "abs_bias_pp"):
                self.assertEqual(r[f], original[f])
        self.assertEqual(Counter(r["method"] for r in data), {"duet48": 6688, "recall48": 6688})
        self.assertTrue(all(float(r["coverage_pct"]) >= 95 for r in data))

    def test_original_cases(self):
        d = next(
            r
            for r in rule.read("losses")
            if r["repeat"] == "7" and r["source"] == r["cohort"] == r["target"] == "all"
        )
        self.assertEqual(
            [int(d[k]) for k in ("trials", "old_upper", "old_lower", "sparse", "before", "before_true")],
            [23680000, 37894, 144, 517513, 37204, 26788],
        )
        self.assertEqual(d["old_upper"], d["upper_plateau"])
        self.assertEqual(d["upper_before"], "0")
        self.assertEqual(int(d["old_upper"]), int(d["upper_restored"]))
        self.assertEqual(
            int(d["old_upper"]) + int(d["old_lower"]),
            int(d["lower_restored"]) + int(d["upper_restored"]) + int(d["old_loss_still"]),
        )
        self.assertEqual(
            int(d["sparse"]),
            sum(int(d[k]) for k in ("reject_raw", "reject_share", "reject_peak", "before_true")),
        )

    def test_fresh_detector(self):
        d = {r["source"]: r for r in rule.read("detector") if r["boards"] == "48" and r["repeat"] == "8"}
        self.assertEqual(d["legacy51"]["sparse"], "0")
        self.assertEqual(d["legacy51"]["applied_recall_pct"], "")
        self.assertEqual(d["legacy51"]["applied_precision_pct"], "")
        for r in (d["all"], d["mix57"]):
            self.assertGreater(float(r["applied_recall_pct"]), float(r["before_recall_pct"]))
            positives = int(r["sparse"])
            for m in ("before", "applied"):
                tp = int(r[m + "_true"])
                fp = int(r[m + "_fp"])
                self.assertAlmostEqual(100 * tp / positives, float(r[m + "_recall_pct"]))
                self.assertAlmostEqual(100 * tp / (tp + fp), float(r[m + "_precision_pct"]))
                self.assertAlmostEqual(100 * fp / (int(r["eligible"]) - positives), float(r[m + "_fpr_pct"]))
            self.assertAlmostEqual(
                100 * (int(r["gained"]) - int(r["lost"])) / int(r["trials"]), float(r["delta_pp"])
            )
        b = {
            r["method"]: r
            for r in rule.read("cohorts")
            if r["repeat"] == "8" and r["source"] == r["cohort"] == r["target"] == "all"
        }
        self.assertEqual(set(b), {"gate48", "duet48", "recall48", "alert_only", "trim_only"})
        for metric in ("width_pp", "excess_pp"):
            self.assertLess(float(b["recall48"][metric]), float(b["duet48"][metric]))
        self.assertAlmostEqual(
            float(b["recall48"]["coverage_pct"]) - float(b["duet48"]["coverage_pct"]),
            float(d["all"]["delta_pp"]),
        )

    def test_secondary_replay(self):
        for row in rule.read("losses"):
            if row["source"] == "mix57" and row["cohort"] == row["target"] == "all":
                self.assertLess(
                    abs(float(row["observed_sparse_pct"]) - float(row["expected_sparse_pct"])), 0.05
                )
                self.assertAlmostEqual(
                    float(row["recall48_sparse_pct"]),
                    100 * int(row["recall48_sparse_hits"]) / int(row["sparse"]),
                )
                self.assertLessEqual(int(row["recall48_sparse_hits"]), int(row["sparse"]))

    def test_tables_from_standard_python(self):
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/recall48.py"),
            "--view",
            "changes",
            "--repeat",
            "8",
            "--source",
            "mixed",
            "--group",
            "paid",
            "--stop",
            "48",
            "--format",
            "json",
        ]
        [row] = json.loads(subprocess.check_output(cmd))
        self.assertEqual(int(row["cells"]), 592)
        self.assertEqual(int(row["missed"]), 0)


if __name__ == "__main__":
    unittest.main()
