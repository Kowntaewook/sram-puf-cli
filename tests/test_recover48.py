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

import flex48
import recall48 as previous
import recover48 as rule

try:
    import numba  # noqa: F401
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
    def test_new_scale_and_bonus(self):
        sizes, seed, t, rows = thin()
        out = rule.estimate(sizes, t, seed, rows)
        se = flex48.estimate(sizes, t, seed, rows)["se_pp"]
        self.assertAlmostEqual(out["interval_se_pp"], se)
        self.assertEqual(out["upper_alert"], out["risk_score"] >= 0.5)
        self.assertEqual(out["upper_buffer"], out["risk_score"] >= 0.02)
        l, h = rule.margins(48, out["offset_se"], out["upper_buffer"], se, out["lower_floor_pp"])
        self.assertAlmostEqual(out["upper_pct"], min(100, out["estimate_pct"] + h))
        self.assertAlmostEqual(out["lower_pct"], max(0, out["estimate_pct"] - l))

    def test_zero_reference_fallback(self):
        sizes = [17] * 3
        rows = measured(sizes, 7, 0.5, [0.0, 0.0, 0.0])
        for r in rows[3:]:
            r["pairs_pct"] = [(r["board"] % 3) * 0.6 if r["group"] == 1 else 0.0] * len(r["pairs_pct"])
        out = rule.estimate(sizes, 0.5, 7, rows)
        self.assertIsNotNone(out["raw_alert"])
        self.assertIsNone(out["risk_score"])
        self.assertEqual(out["width_pp"], out["recall48_width_pp"])

    def test_lower_floor_and_two_thresholds(self):
        self.assertLess(rule.BUFFER, rule.ALARM)
        l, h = rule.margins(48, 0.1, False, 0.1, 0.5)
        self.assertEqual(l, 0.5)
        self.assertAlmostEqual(h, 0.16)
        self.assertAlmostEqual(rule.margins(48, 0.1, True, 0.1, 0.5)[1], 0.35)
        self.assertAlmostEqual(rule.margins(48, 3.0, True, 0.1, 0.0)[0], 0.025)

    def test_schedule_and_input(self):
        sizes, seed, t, rows = thin()
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/recover48.py"),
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
                    if new["risk_score"] is None:
                        self.assertEqual({k: new[k] for k in old}, old)
        rows = measured([17] * 3, 31, 0.2, [1.0] * 3)
        for r in rows:
            r["pairs_pct"] = [1.0] * len(r["pairs_pct"])
        self.assertEqual(rule.estimate([17] * 3, 0.2, 31, rows)["status"], "unresolved")


@unittest.skipIf(np is None, "Array checks require NumPy and Numba")
class Vector(unittest.TestCase):
    def compare(self, sizes, seed, t, rows):
        import recover48_design as design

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
                bank["recover48"][:, 0],
                [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                rtol=0,
                atol=1e-11,
            )
            self.assertEqual(bool(info[2][0]) if info[0][0] else None, live["upper_alert"])
            self.assertEqual(bool(info[3][0]), live["risk_score"] is not None)
            if live["risk_score"] is not None:
                self.assertAlmostEqual(live["offset_se"], info[6][0])
                self.assertEqual(live["upper_buffer"], info[4][0])
                self.assertAlmostEqual(live["estimate_pct"], bank["recall48"][0, 0])
                x = rule.features(sizes, rows, t, live["estimate_pct"])
                vx = design.features(*args[1], f.sizes, args[0][0][0][0], f.offsets[full], n, b)[0]
                np.testing.assert_allclose(x, vx, rtol=0, atol=1.1e-8)
                self.assertAlmostEqual(
                    live["risk_score"],
                    1 / (1 + math.exp(-design.evaluate(vx[None, :], *design.packed(b, 1))[0])),
                )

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

    def test_vector_controls(self):
        import recover48_design as design

        rng = np.random.default_rng(73)
        for data in (rng.uniform(0.1, 14.0, (60, 36)), rng.uniform(98.0, 100.0, (60, 36))):
            f = design.Survey(data, [20] * 3)
            for b in (24, 30, 36, 48):
                bank, info = design.draw(f, np.arange(300), min(b, 30), b, rng, True)
                point, lo, hi = bank["recover48"]
                for record in bank.values():
                    np.testing.assert_array_equal(point, record[0])
                self.assertTrue(((lo >= 0) & (lo <= point) & (point <= hi) & (hi <= 100)).all())
                self.assertTrue((hi >= bank["alarm_buffer"][2]).all())
                self.assertTrue((lo <= bank["no_floor"][1]).all())
                self.assertTrue((bank["alarm_buffer"][2] >= bank["no_buffer"][2]).all())
                counted = design.observed_counts(bank, info, f.truth)
                self.assertEqual(counted["trials"], 300)


class Reports(unittest.TestCase):
    def test_replayed_cost_and_point_errors(self):
        def match(view, fields):
            past = {
                (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop")): r
                for r in previous.read(view)
                if r["method"] == "recall48" and r["repeat"] == "8"
            }
            seen = {}
            for r in rule.read(view):
                k = (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop"))
                if r["method"] == "recall48" and r["repeat"] == "8":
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
            if r["repeat"] == "9" and r["method"] == "recover48" and r["supported"] == "1"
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
            if r["repeat"] == "9" and r["source"] == "mixed" and r["group"] == "paid" and r["stop"] == "all"
        ]
        self.assertEqual(len(changes), 1)
        row = changes[0]
        self.assertEqual(int(row["cells"]), 1632)
        self.assertLess(float(row["width_pp"]), float(row["old_width_pp"]))
        self.assertEqual(int(row["missed"]), 0)

    def test_lower_losses_and_sampling_decomposition(self):
        (r,) = [
            r
            for r in rule.read("losses")
            if r["repeat"] == "8" and r["source"] == r["cohort"] == r["target"] == "all"
        ]
        self.assertEqual(
            [int(r[k]) for k in ("trials", "past", "past_cut", "past_sparse", "sparse", "sparse_old")],
            [23680000, 62726, 62726, 5, 517816, 431074],
        )
        self.assertEqual(int(r["missed_before_quiet"]), 45793)
        self.assertEqual(int(r["missed_before_alert"]), 40949)
        self.assertGreater(int(r["past_restored"]), int(r["past"]) * 0.99)
        self.assertLess(float(r["past_sampling_mean_pp"]) + float(r["past_reading_mean_pp"]), 0.0)
        self.assertGreater(float(r["missed_sampling_mean_pp"]) + float(r["missed_reading_mean_pp"]), 0.0)

    def test_mixed_events_and_sparse_bounds(self):
        signals = rule.read("signals")
        for group in ("stops", "paid"):
            part = [r for r in signals if r["repeat"] == "9" and r["group"] == group]
            (report,) = [
                r
                for r in rule.read("sparse")
                if r["repeat"] == "9"
                and r["group"] == group
                and r["source"] == r["stop"] == "all"
                and r["method"] == "recover48"
            ]
            supported = [r for r in part if int(r["sparse"])]
            self.assertEqual(int(report["trials"]), sum(int(r["sparse"]) for r in part))
            self.assertEqual(int(report["hits"]), sum(int(r["sparse_new"]) for r in part))
            self.assertEqual(int(report["nonempty"]), len(supported))
            self.assertAlmostEqual(
                float(report["minimum_pct"]),
                min(100 * int(r["sparse_new"]) / int(r["sparse"]) for r in supported),
            )
            self.assertGreaterEqual(float(report["minimum_pct"]), 95.0)
            for r in part:
                self.assertEqual(
                    int(r["sparse"]),
                    int(r["sparse_new"]) + int(r["sparse_new_low"]) + int(r["sparse_new_high"]),
                )
                self.assertEqual(int(r["sparse_buffer_only"]), int(r["sparse_new"]) - int(r["sparse_strict"]))

    def test_empty_denominator_and_cost(self):
        rows = [r for r in rule.read("sparse") if r["source"] == "legacy51" and r["stop"] == "48"]
        self.assertTrue(rows)
        for r in rows:
            self.assertEqual(r["trials"], "0")
            self.assertEqual(r["pooled_pct"], "")
            self.assertEqual(r["minimum_pct"], "")
        for r in rule.read("cost"):
            if r["target"]:
                n = rule.PREFIX[float(r["target"])]
                self.assertAlmostEqual(float(r["records"]), 6 * n + 3 * float(r["boards"]))

    def test_matched_detector(self):
        (d,) = [
            r
            for r in rule.read("detector")
            if r["repeat"] == "9" and r["source"] == "all" and r["boards"] == "48"
        ]
        for f in ("before", "applied"):
            self.assertAlmostEqual(float(d[f + "_recall_pct"]), 100 * int(d[f + "_true"]) / int(d["sparse"]))
            self.assertAlmostEqual(float(d[f + "_precision_pct"]), 100 * int(d[f + "_true"]) / int(d[f]))
        self.assertGreaterEqual(float(d["applied_recall_pct"]), float(d["before_recall_pct"]))
        self.assertGreater(float(d["applied_precision_pct"]), float(d["before_precision_pct"]))
        self.assertGreater(int(d["sparse_buffer_only"]), 0)
        self.assertEqual(int(d["lost"]), int(d["new_high"]) + int(d["new_low"]))
        self.assertEqual(
            int(d["sparse_saved"]) - int(d["sparse_lost"]), int(d["sparse_new"]) - int(d["sparse_old"])
        )

    def test_development_and_additional(self):
        d = [
            r
            for r in rule.read("transfer")
            if r["repeat"] == "9"
            and r["source"] == "all"
            and r["boards"] == "48"
            and r["method"] == "recover48"
        ]
        self.assertEqual({r["split"]: int(r["cells"]) for r in d}, {"original": 192, "additional": 400})
        self.assertEqual(
            sum(int(r["trials"]) for r in d),
            sum(
                int(r["sparse"])
                for r in rule.read("signals")
                if r["repeat"] == "9" and r["group"] == "paid" and r["boards"] == "48"
            ),
        )

    def test_tables_from_standard_python(self):
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/recover48.py"),
            "--view",
            "changes",
            "--repeat",
            "9",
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
