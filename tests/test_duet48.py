"""Regression, measurement isolation, endpoint logic and matched replay checks."""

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
from test_gate48 import enrich

import duet48 as rule
import flex48
import gate48 as previous

try:
    import numpy as np
except ImportError:
    np = None


def borderline():
    sizes = [12, 7, 10, 22]
    pilots = [5.1, 14.1, 14.1]
    rows = measured(sizes, 13, 0.4, pilots)
    for row, mean in zip(rows, pilots + [11.1] * 22 + [12.1] + [13.1] * 22, strict=True):
        delta = [0.25] * 8 + [-0.25] * 8 + [0.0] * 20 if len(row["positions"]) == 9 else [0.0] * 3
        row["pairs_pct"] = [mean + d for d in delta]
    return sizes, 13, 0.4, rows


class Live(unittest.TestCase):
    def test_cut_and_alert_decisions(self):
        self.assertEqual(rule.policy(True, 0.55, 0.25, 0.75, 0.2), (True, True, 0.2, 0))
        self.assertEqual(rule.policy(False, 0.55, 0.25, 0.75, 0.2), (True, False, 0.2, 0))
        self.assertEqual(rule.policy(True, 0.55, 0.2, 0.75, 0.2), (True, True, 0, 0))
        self.assertEqual(rule.policy(True, 0.54, 0.25, 0.75, 0.2), (False, False, 0.2, 0))
        self.assertEqual(rule.policy(True, 0.54, 0.14, 0.74, 0.1), (False, False, 0, 0.25))
        self.assertEqual(rule.policy(True, 0.54, 0.15, 0.74, 0.1), (False, False, 0, 0))
        self.assertEqual(rule.policy(True, 0.54, 0.14, 0.75, 0.1), (False, False, 0, 0))
        self.assertEqual(rule.policy(True, 0.6, 0.26, 0.6, 0.2, False), (False, False, 0, 0))
        for mid, cut in [(-1, 0.25), (0.025, 0.25), (0.05, 0.125), (0.075, 0.0), (0.099, 0.0)]:
            self.assertAlmostEqual(rule.policy(False, 0.5, 0.17, 0.3, mid)[3], cut)

    def test_threshold_roundoff(self):
        for delta in (-5e-15, 0.0, 5e-15):
            self.assertEqual(rule.policy(True, 0.55 + delta, 0.25 + delta, 0.8, 0.2), (True, True, 0.2, 0.0))
        self.assertEqual(rule.policy(True, 0.55, 0.25 - 1e-8, 0.8, 0.2)[2], 0.0)
        sizes, seed, t, rows = borderline()
        result = rule.estimate(sizes, t, seed, rows)
        self.assertAlmostEqual(result["record_peak"], 0.25)
        self.assertEqual(result["lower_cut"], 0.2)

    def test_schedule_and_input(self):
        sizes, seed, t, rows = borderline()
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/duet48.py"),
            "--seed",
            str(seed),
            "--target",
            str(t),
            "--sizes",
            *map(str, sizes),
        ]
        plan = json.loads(subprocess.check_output([*cmd, "--schedule", "--pilot", "5.1", "14.1", "14.1"]))
        self.assertEqual(plan, [{k: v for k, v in row.items() if k != "pairs_pct"} for row in rows])
        live = json.loads(subprocess.check_output([*cmd, "--input", "-"], input=json.dumps(rows).encode()))
        self.assertEqual(live, rule.estimate(sizes, t, seed, rows))
        rows[0]["pairs_pct"].pop()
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

    def test_record_order(self):
        sizes, seed, t, rows = borderline()
        a = rule.estimate(sizes, t, seed, rows)
        order = [2, 0, 1, 4, 6, 8, 3, 5, 7]
        permutation = [flex48.PAIRS.index(tuple(sorted((order[i], order[j])))) for i, j in flex48.PAIRS]
        for row in rows[:24]:
            row["pairs_pct"] = [row["pairs_pct"][j] for j in permutation]
        b = rule.estimate(sizes, t, seed, rows)
        for name in ("group_share", "record_peak", "agreement", "lower_cut", "upper_cut", "width_pp"):
            self.assertAlmostEqual(a[name], b[name])


@unittest.skipIf(np is None, "Array checks require NumPy")
class Vector(unittest.TestCase):
    def compare(self, sizes, seed, t, rows):
        import duet48_design as design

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
                bank["duet48"][:, 0],
                [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                rtol=0,
                atol=1e-11,
            )
            self.assertEqual(bool(info[2][0]) if info[0][0] else None, live["upper_alert"])
            if live["group_share"] is not None:
                for field, x in zip(
                    ("lower_cut", "upper_cut", "group_share", "record_peak", "agreement"),
                    info[3:8],
                    strict=True,
                ):
                    self.assertAlmostEqual(live[field], x[0])

    def test_live_vs_batch_on_threshold(self):
        self.compare(*borderline())

    def test_live_vs_batch(self):
        for sizes in ([51], [17] * 3, [12, 7, 10, 22, 6], [1, 15, 35]):
            for t in rule.PREFIX:
                for pilots in ([3.0, 3.0, 3.0], [1.0, 1.0 + 5.5 * t, 1.0 + 11 * t], [1.0, 1.0, 14.0]):
                    rows = measured(sizes, 31, t, pilots)
                    if sizes[0] == 17:
                        enrich(rows)
                    self.compare(sizes, 31, t, rows)

    def test_coincident_flag_and_trim(self):
        sizes = [17] * 3
        rows = measured(sizes, 31, 0.2, [5.0, 5.0, 1.0])
        enrich(rows)
        for row in rows[:36]:
            row["pairs_pct"] = [x + (0.7 if k < 8 else -0.2) for k, x in enumerate(row["pairs_pct"])]
        out = rule.estimate(sizes, 0.2, 31, rows)
        self.assertTrue(out["upper_alert"])
        self.assertEqual(out["lower_cut"], 0.2)
        self.compare(sizes, 31, 0.2, rows)

    def test_controls_and_bounds(self):
        import duet48_design as design

        rng = np.random.default_rng(23)
        data = rng.uniform(0, 0.05, (60, 36))
        data[:4] += 50
        for sample in (data, 100 - data):
            survey = design.Survey(sample, [20] * 3)
            for b in (24, 30, 36, 48):
                bank, _info = design.draw(survey, np.arange(1000), min(b, 30), b, rng, True)
                if b < 48:
                    for name in ("duet48", "alert_only", "trim_only"):
                        np.testing.assert_array_equal(bank[name], bank["gate48"])
                point, lo, hi = bank["duet48"]
                self.assertTrue(((lo >= 0) & (hi <= 100) & (lo <= point) & (point <= hi)).all())
                self.assertTrue((hi >= bank["trim_only"][2]).all())
                np.testing.assert_array_equal(lo, bank["trim_only"][1])
                np.testing.assert_array_equal(bank["alert_only"][1], bank["gate48"][1])


class Reports(unittest.TestCase):
    def test_replayed_cost_and_point_errors(self):
        def match(view, fields):
            past = {
                (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop")): r
                for r in previous.read(view)
                if r["method"] == "gate48"
            }
            seen = {}
            for r in rule.read(view):
                k = (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop"))
                if r["method"] == "gate48" and r["repeat"] != "7":
                    self.assertEqual(past.pop(k), r)
                if view == "cost":
                    self.assertLessEqual(int(r["peak"]), 48)
                value = tuple(r[f] for f in fields)
                self.assertEqual(seen.setdefault(k, value), value)
            self.assertFalse(past)
            return len(seen)

        self.assertEqual(
            match("cost", ("boards", "records", "stop24", "stop36", "stop48", "peak", "trials")), 5016
        )
        self.assertEqual(
            match(
                "cells",
                ("truth_pct", "status", "supported", "trials", "rmse_pp", "bias_pp", "abs_bias_pp", "family"),
            ),
            28200,
        )

    def test_fresh_design(self):
        cells = [
            r
            for r in rule.read("cells")
            if r["repeat"] == "7" and r["method"] == "duet48" and r["supported"] == "1"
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
            if r["repeat"] == "7" and r["source"] == "mixed" and r["group"] == "paid" and r["stop"] == "all"
        ]
        self.assertEqual(len(changes), 1)
        row = changes[0]
        self.assertEqual(int(row["cells"]), 1632)
        self.assertLess(float(row["width_pp"]), float(row["old_width_pp"]))
        self.assertLess(float(row["excess_pp"]), float(row["old_excess_pp"]))

    def test_original_cases_and_loss_direction(self):
        rows = {
            (r["repeat"], r["cohort"], r["source"]): r for r in rule.read("losses") if r["target"] == "all"
        }
        old = rows["5", "all", "all"]
        for name, n in (("prior_loss", 6984), ("cut_low", 4059), ("cut_high", 3812), ("trials", 592 * 40000)):
            self.assertEqual(int(old[name]), n)
        self.assertEqual(int(old["restored"]) + int(old["not_restored"]), 7871)
        self.assertEqual(int(rows["5", "wider160", "all"]["cut_low"]), 4057)
        self.assertEqual(int(rows["5", "wider160", "all"]["cut_high"]), 0)
        for r in rows.values():
            self.assertEqual(int(r["new_low"]) + int(r["new_high"]), int(r["lost"]))
            self.assertGreaterEqual(int(r["prior_loss"]), int(r["prior_preserved"]))
            self.assertGreaterEqual(int(r["cut_low"]), int(r["low_restored"]))
            self.assertGreaterEqual(int(r["cut_high"]), int(r["high_restored"]))

    def test_fixed_cohort(self):
        for rep in ("5", "6", "7"):
            records = [r for r in rule.read("cohorts") if r["source"] == "all" and r["repeat"] == rep]
            cohort = {r["cohort"]: r for r in records}
            self.assertEqual(int(cohort["wider160"]["cells"]), 160)
            self.assertEqual(int(cohort["wider160"]["first_present"]), 0)
            self.assertEqual(int(cohort["other432"]["first_present"]), 432)
            self.assertEqual(int(cohort["all"]["cells"]), 592)
            for c in ("all", "wider160"):
                row = cohort[c]
                self.assertLess(float(row["duet48_width_pp"]), float(row["gate48_width_pp"]))
                self.assertLess(float(row["duet48_coverage_pct"]), float(row["gate48_coverage_pct"]))
                self.assertGreaterEqual(float(row["duet48_min_pct"]), 95.0)
            self.assertAlmostEqual(
                float(cohort["all"]["gate48_width_pp"]),
                sum(
                    float(cohort[c]["gate48_width_pp"]) * int(cohort[c]["cells"]) / 592
                    for c in ("wider160", "other432")
                ),
            )

    def test_alert_denominators_and_ablation(self):
        rows = rule.read("detector")
        for rep in ("5", "6", "7"):
            det = {r["boards"]: r for r in rows if r["repeat"] == rep and r["source"] == "all"}
            self.assertEqual(int(det["all"]["trials"]), 1632 * 40000)
            self.assertEqual(det["48"]["before_precision_pct"], "")
            self.assertEqual(int(det["48"]["before"]), 0)
            self.assertGreater(int(det["48"]["overlap"]), 0)
            for r in det.values():
                self.assertAlmostEqual(
                    float(r["applied_precision_pct"]), 100 * int(r["applied_true"]) / int(r["applied"])
                )
                self.assertAlmostEqual(
                    float(r["applied_recall_pct"]), 100 * int(r["applied_true"]) / int(r["sparse"])
                )
            self.assertEqual(
                int(det["all"]["applied"]) - int(det["48"]["applied"]), int(det["all"]["before"])
            )
            comp = {
                r["method"]: float(r["coverage_pct"])
                for r in rule.read("summary")
                if r["source"] == "mixed"
                and r["repeat"] == rep
                and r["group"] == "paid"
                and r["stop"] == "48"
            }
            self.assertAlmostEqual(comp["duet48"] - comp["gate48"], float(det["48"]["delta_pp"]))
            self.assertAlmostEqual(
                comp["duet48"] - comp["trim_only"] - comp["alert_only"] + comp["gate48"],
                100 * int(det["48"]["interaction"]) / int(det["48"]["trials"]),
            )

    def test_unchanged_early_stops_and_asymmetric_bounds(self):
        banks = {}
        for r in rule.read("cells"):
            if r["group"] == "natural" or r["supported"] != "1":
                continue
            key = tuple(r[f] for f in ("source", "scenario", "target", "repeat", "group", "stop"))
            banks.setdefault(key, {})[r["method"]] = r
        for k, b in banks.items():
            if k[-1] != "48":
                for field in ("width_pp", "hits", "low_pct"):
                    self.assertEqual(b["gate48"][field], b["duet48"][field])
            if "alert_only" in b:
                self.assertGreaterEqual(int(b["alert_only"]["hits"]), int(b["gate48"]["hits"]))
                self.assertGreaterEqual(int(b["duet48"]["hits"]), int(b["trim_only"]["hits"]))
        self.assertEqual(len(rule.read("events")), 8)
        self.assertEqual(sum(int(r["cells"]) for r in rule.read("widths") if r["group"] == "all"), 2240)

    def test_matched_window_view(self):
        cmd = [sys.executable, "-BS", str(ROOT / "src/duet48.py"), "--format", "json"]
        cohort = json.loads(
            subprocess.check_output(
                [*cmd, "--view", "cohorts", "--source", "all", "--repeat", "6", "--cohort", "wider160"]
            )
        )
        self.assertEqual(len(cohort), 1)
        rows = json.loads(subprocess.check_output([*cmd, "--view", "neighbours", "--repeat", "6"]))
        self.assertEqual(len(rows), 160)
        self.assertEqual(sum(int(r["neighbours"]) for r in rows), 864)
        self.assertAlmostEqual(fmean(r["index_raw_pct"] for r in rows), cohort[0]["raw_pct"])
        self.assertAlmostEqual(fmean(r["matched_raw_pct"] for r in rows), 4.119288194444445)

    def test_assignment_error(self):
        rows = [r for r in rule.read("signals") if r["repeat"] == "7" and r["boards"] == "48"]
        n = 40000
        self.assertEqual(len(rows), 592)
        variances = []
        for r in rows:
            g, l = int(r["gained"]), int(r["lost"])
            d = (g - l) / n
            variances.append((g * (1 - d) ** 2 + l * (-1 - d) ** 2 + (n - g - l) * d**2) / (n - 1))
        result = next(
            r
            for r in rule.read("detector")
            if r["repeat"] == "7" and r["source"] == "all" and r["boards"] == "48"
        )
        self.assertAlmostEqual(float(result["mcse_pp"]), 100 * (fmean(variances) / n / len(rows)) ** 0.5)


if __name__ == "__main__":
    unittest.main()
