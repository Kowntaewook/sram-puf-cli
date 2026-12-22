"""End-to-end measurements, numerical boundaries and paired replay checks."""

import csv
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
from test_tailfit48 import SIZES, thin

import flex48
import limit48 as previous
import risk48 as rule

try:
    import numba  # noqa: F401
    import numpy as np
except ImportError:
    np = None


class Live(unittest.TestCase):
    def test_scalar_floor_and_guard(self):
        x = [0.0] * 34
        low, high = rule.margins(x, 0.5, 0.5, 0.5, 0.7, True, 2.0, 3.0)
        self.assertAlmostEqual(low, 0.57 * 3.0)
        self.assertTrue(0.12 <= high <= 0.7 + 2.0 * 1.1 * 0.36)
        self.assertEqual(rule.margins(x, 0.5, 0.5, -2.0, -2.0, True, 2.0, 0.0), (0.16, 0.12))

    def test_risk_and_measured_features(self):
        x = [0.0] * 34

        def predict(score, noise, control=False):
            x[19], x[26] = score, noise
            return rule.margins(x, 0.5, 0.5, 1.0, 1.0, score >= 0.02, 1.0, 0.0, score_only=control)

        for p in (0.0001, 0.01, 0.01999999, 0.02, 0.1, 0.49999999, 0.50, 0.80):
            l, h = predict(p, 0.7)
            self.assertTrue(0.86 <= l <= 1.19)
            self.assertTrue(0.70 <= h <= 1.40)
            self.assertEqual(predict(p, 0.7, True), predict(p, 2.0, True))
        self.assertNotEqual(predict(0.12, 0.7), predict(0.12, 2.0))
        self.assertNotEqual(predict(0.03, 1.0), predict(0.4, 1.0))

    def test_measured_schedule(self):
        sizes, seed, t, rows = thin()
        out = rule.estimate(sizes, t, seed, rows)
        old = previous.estimate(sizes, t, seed, rows)
        self.assertTrue(out["adjusted_margins"])
        self.assertEqual(out["limit48_width_pp"], old["width_pp"])
        for field in (
            "records",
            "upper_alert",
            "upper_buffer",
            "estimate_pct",
            "interval_se_pp",
            "risk_score",
        ):
            self.assertEqual(out[field], old[field])
        self.assertAlmostEqual(out["lower_floor_pp"], 0.57 * old["tailfit48_lower_floor_pp"])
        self.assertIsNotNone(out["matched_se"])
        for end in ("lower", "upper"):
            self.assertAlmostEqual(out[end + "_margin_pp"] - old[end + "_margin_pp"], out[end + "_change_pp"])
        self.assertEqual(out["sides48_lower_floor_pp"], old["sides48_lower_floor_pp"])

    def test_prior_floor_is_reported_separately(self):
        rows = measured(SIZES, 17, 0.2, [5, 9, 5])
        for row in rows[3:]:
            g = row["group"]
            score = 1.0 + row["board"] % 6 if g == 3 else 10.0 if g == 4 else 6.3
            row["pairs_pct"] = [score] * len(row["pairs_pct"])
        old = previous.estimate(SIZES, 0.2, 17, rows)
        new = rule.estimate(SIZES, 0.2, 17, rows)
        self.assertTrue(new["adjusted_margins"])
        self.assertGreater(old["sides48_lower_floor_pp"], 0)
        self.assertEqual(new["sides48_lower_floor_pp"], old["sides48_lower_floor_pp"])
        self.assertAlmostEqual(new["lower_floor_pp"], 0.57 * old["tailfit48_lower_floor_pp"])
        self.assertGreaterEqual(new["lower_margin_pp"] + 1e-12, new["lower_floor_pp"])
        self.assertGreater(new["lower_margin_pp"], 0.0)

    def test_schedule_and_input(self):
        sizes, seed, t, rows = thin()
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/risk48.py"),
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
                    self.assertEqual(new["upper_alert"], old["upper_alert"])
                    if new["upper_quantile_se"] is None:
                        self.assertEqual({k: new[k] for k in old}, old)
        rows = measured([17] * 3, 31, 0.2, [1.0] * 3)
        for r in rows:
            r["pairs_pct"] = [1.0] * len(r["pairs_pct"])
        self.assertEqual(rule.estimate([17] * 3, 0.2, 31, rows)["status"], "unresolved")


@unittest.skipIf(np is None, "Array checks require NumPy and Numba")
class Vector(unittest.TestCase):
    def compare(self, sizes, seed, t, rows):
        import risk48_design as design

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
            picks = np.array([[r["board"] - 1 for r in rows[3:]]])
            col = np.array(
                [[flex48.TRIPLES.index(tuple(k - 1 for k in row["positions"])) for row in rows[n:]]],
                dtype=int,
            )
            for board, index, row in zip(picks[0, n - 3 :], col[0], rows[n:], strict=True):
                data[board, list(flex48.INDEX[index])] = row["pairs_pct"]
            f = design.Survey(data, sizes)
            bank, info = design.predict(f, args, full, picks, col, n, b, True)
            np.testing.assert_allclose(
                bank["risk48"][:, 0],
                [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                rtol=0,
                atol=1e-11,
            )
            import limit48_design

            frozen, ref = limit48_design.predict(f, args, full, picks, col, n, b, True)
            np.testing.assert_array_equal(ref[1], info[1])
            np.testing.assert_array_equal(frozen["limit48"], bank["limit48"])
            self.assertEqual(bool(info[1][0]) if info[0][0] else None, live["upper_alert"])
            self.assertEqual(live["adjusted_margins"], b == 48 and bool(info[2][0]))
            if live["adjusted_margins"]:
                self.assertAlmostEqual(live["upper_quantile_se"], info[6][0])
                self.assertAlmostEqual(live["sides48_lower_floor_pp"], 0.75 * info[8][0])
                self.assertAlmostEqual(live["matched_se"], info[9][0])
                np.testing.assert_allclose(
                    design.extra.build(f, args, full, picks, col, info[7], n)[0],
                    rule.within48.extras(sizes, rows, n, live["interval_se_pp"]),
                    rtol=0,
                    atol=1.01e-8,
                )
                self.assertEqual(live["upper_buffer"], info[3][0])
            else:
                np.testing.assert_array_equal(bank["limit48"], bank["risk48"])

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

    def test_alerted_draw(self):
        rows = measured(SIZES, 1, 0.3, [5, 9, 5])
        for row in rows[3:]:
            g = row["group"]
            score = (
                (0 if row["board"] % 5 == 1 else 2.35 if row["board"] % 5 else 3.1)
                if g == 3
                else 6.2
                if g == 4
                else 5
            )
            row["pairs_pct"] = [score] * len(row["pairs_pct"])
        self.assertTrue(rule.estimate(SIZES, 0.3, 1, rows)["upper_alert"])
        self.compare(SIZES, 1, 0.3, rows)

    def test_control_paths(self):
        import risk48_design as design

        rng = np.random.default_rng(716)
        f = design.Survey(rng.uniform(0.1, 13.0, (57, 36)), SIZES)
        bank, info = design.draw(f, np.arange(500), 24, 48, rng, True)
        old, new = bank["limit48"], bank["risk48"]
        for name, rows in bank.items():
            np.testing.assert_array_equal(old[0], rows[0], err_msg=name)
            self.assertTrue(
                ((0 <= rows[1]) & (rows[1] <= rows[0]) & (rows[0] <= rows[2]) & (rows[2] <= 100)).all()
            )
        np.testing.assert_array_equal(bank["lower_only"][1], new[1])
        np.testing.assert_array_equal(bank["lower_only"][2], old[2])
        np.testing.assert_array_equal(bank["upper_only"][1], old[1])
        np.testing.assert_array_equal(bank["upper_only"][2], new[2])
        np.testing.assert_array_equal(bank["floor_only"][2], info[10])
        np.testing.assert_array_equal(bank["floor_only"][1], bank["within48"][1])
        self.assertTrue((info[10] <= bank["within48"][2]).all())
        protected = info[3].astype(bool)
        np.testing.assert_array_equal(info[11][protected], info[10][protected])
        np.testing.assert_array_equal(info[11][~protected], old[2, ~protected])
        self.assertEqual(design.observed_counts(bank, info, f.truth)["trials"], 500)

    def test_upper_accounting_and_boundary(self):
        import risk48_design as d

        old = np.array([[2.0] * 4, [1.0] * 4, [2.9, 3.0, 3.3, 3.4]])
        earlier = old.copy()
        earlier[2] = [3.0, 2.8, 3.2, 3.0]
        new = old.copy()
        new[2] = [3.0, 3.0, 2.9, 3.0]
        bank = dict.fromkeys(d.CONTROLS, old)
        bank.update(within48=earlier, limit48=old, risk48=new)
        yes, no = np.ones(4), np.zeros(4)
        info = np.stack(
            [yes, no, yes, no, no, no, no, yes, no, no, old[2], old[2], no, no, [2.7, 2.8, 3.0, 3.0]]
        )
        out = d.observed_counts(bank, info, 3.0)
        self.assertEqual(
            [out[k] for k in ("past", "past_restored", "past_saved", "new_high", "past_both")], [1] * 5
        )
        self.assertAlmostEqual(out["past_sampling_sum"], 0.3)
        self.assertAlmostEqual(out["past_reading_sum"], 0.7)


class Reports(unittest.TestCase):
    def test_replayed_cost_and_point_errors(self):
        def match(view, fields):
            past = {
                (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop")): r
                for r in previous.read(view)
                if r["method"] == "limit48" and r["repeat"] == "13"
            }
            seen = {}
            for r in rule.read(view):
                k = (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop"))
                if r["method"] == "limit48" and r["repeat"] == "13":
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
            if r["repeat"] == "14" and r["method"] == "risk48" and r["supported"] == "1"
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
            if r["repeat"] == "14" and r["source"] == "mixed" and r["group"] == "paid" and r["stop"] == "all"
        ]
        self.assertEqual(len(changes), 1)
        row = changes[0]
        self.assertEqual(int(row["cells"]), 1632)
        self.assertLess(float(row["width_pp"]), float(row["old_width_pp"]))
        self.assertEqual(int(row["missed"]), 0)

    def test_loss_denominators(self):
        (r,) = [
            r
            for r in rule.read("losses")
            if r["repeat"] == "13" and r["source"] == r["cohort"] == r["target"] == "all"
        ]
        self.assertEqual(
            [
                int(r[k])
                for k in (
                    "trials",
                    "old_low",
                    "old_high",
                    "past",
                    "past_saved",
                    "sparse",
                    "sparse_old_low",
                    "sparse_old_high",
                )
            ],
            [23680000, 121365, 137102, 37573, 10559, 517828, 934, 1081],
        )
        self.assertGreater(int(r["past_restored"]), 0)
        self.assertGreater(float(r["past_earlier_margin_mean_pp"]), float(r["past_old_margin_mean_pp"]))
        d = float(r["past_sampling_mean_pp"]) + float(r["past_reading_mean_pp"])
        self.assertGreater(d, float(r["past_old_margin_mean_pp"]))
        self.assertLess(d, float(r["past_earlier_margin_mean_pp"]))

    def test_independent_replay_and_alerts(self):
        def key(r):
            return tuple(r[k] for k in ("source", "scenario", "group", "target", "stop"))

        old = {key(r): r for r in previous.read("signals") if r["repeat"] == "13"}
        counts = Counter()
        for r in rule.read("signals"):
            if r["repeat"] == "13":
                prior = old.pop(key(r))
                for k in ("applied", "applied_true", "eligible", "sparse", "protected", "model", "trials"):
                    self.assertEqual(r[k], prior[k])
                self.assertEqual(r["past"], prior["new_high"])
                self.assertEqual(r["sparse_old"], prior["sparse_new"])
                self.assertEqual(r["old_low"], prior["total_low"])
                self.assertEqual(r["old_high"], prior["total_high"])
            else:
                n = int(r["sparse"])
                if n:
                    counts[r["group"]] += 1
                    hits = int(r["sparse_new"])
                    self.assertEqual(n, hits + int(r["sparse_new_low"]) + int(r["sparse_new_high"]))
                    self.assertGreaterEqual(hits / n, 0.95)
                else:
                    self.assertEqual((r["source"], r["stop"]), ("legacy51", "48"))
            if r["boards"] != "48":
                self.assertEqual((r["gained"], r["lost"]), ("0", "0"))
            self.assertEqual(int(r["new_low"]) + int(r["new_high"]), int(r["lost"]))
            self.assertEqual(int(r["old_low"]) + int(r["new_low"]) - int(r["saved_low"]), int(r["total_low"]))
            self.assertEqual(
                int(r["old_high"]) + int(r["new_high"]) - int(r["saved_high"]), int(r["total_high"])
            )
        self.assertFalse(old)
        self.assertEqual(counts, {"stops": 1485, "paid": 1336})

    def test_selected_cohort_is_locked(self):
        def gather(records, rep):
            return {
                (r["source"], r["scenario"], r["target"]): r
                for r in records
                if r["repeat"] == rep and r["group"] == "paid" and r["stop"] == "48" and int(r["sparse"])
            }

        def diff(r, side):
            return abs(int(r["sparse_" + side + "_low"]) - int(r["sparse_" + side + "_high"]))

        import sides48

        prev = gather(sides48.read("signals"), "11")
        fixed = {k for k, v in prev.items() if diff(v, "new") > diff(v, "old")}
        self.assertEqual(len(fixed), 225)
        self.assertEqual(len(prev) - len(fixed), 71)
        fresh = gather(rule.read("signals"), "14")
        self.assertEqual(set(fresh), set(prev))
        selected = [fresh[k] for k in fixed]
        compare = {}
        for r in rule.read("history"):
            if r["repeat"] != "14" or r["subset"] != "worse225":
                continue
            side = {"within48": "earlier", "limit48": "old", "risk48": "new"}[r["method"]]
            mean = sum(100 * diff(v, side) / int(v["sparse"]) for v in selected) / 225
            self.assertAlmostEqual(mean, float(r["mean_gap_pp"]))
            compare[side] = mean
        self.assertEqual(set(compare), {"old", "new", "earlier"})
        with (rule.OUT / "conditions.csv").open(newline="") as f:
            table = [v for v in csv.DictReader(f) if v["repeat"] == "14"]
        self.assertEqual(len(table), 592)
        for row in table:
            label = (row["source"], row["scenario"], row["target"])
            self.assertEqual(row["subset"] in ("lower111", "upper114"), label in fixed)
            if not int(row["sparse"]):
                self.assertEqual(row["risk48_sparse_gap_pp"], "")
                continue
            v = fresh[label]
            for m, side in (("within48", "earlier"), ("limit48", "old")):
                delta = (diff(v, "new") - diff(v, side)) * 100 / int(v["sparse"])
                self.assertAlmostEqual(float(row["gap_change_vs_" + m + "_pp"]), delta)

    def test_paths_reconcile(self):
        for r in rule.read("mechanism"):
            self.assertEqual(int(r["net"]), int(r["added"]) - int(r["recovered"]))
            self.assertEqual(
                int(r["net"]),
                sum(int(r[k]) for k in ("minimum_change", "unprotected_change", "protected_change")),
            )
            if r["repeat"] == "13" and r["source"] == r["target"] == r["cohort"] == "all":
                self.assertEqual(int(r["net"]), 27014)
                self.assertEqual(
                    sum(int(r[k]) for k in ("no_protection_net", "quiet_net", "alert_net")), 27014
                )

    def test_historical_worst(self):
        rows = [r for r in rule.read("conditions") if r["repeat"] == "13" and int(r["sparse"])]
        self.assertEqual(len(rows), 296)
        r = max(rows, key=lambda r: float(r["limit48_sparse_gap_pp"]))
        self.assertEqual((r["source"], r["scenario"], r["target"]), ("mix57", "new_43", "0.4"))
        self.assertEqual(
            [int(r[k]) for k in ("limit48_sparse_low", "limit48_sparse_high", "sparse")], [0, 12, 1414]
        )
        self.assertAlmostEqual(float(r["limit48_sparse_gap_pp"]), 1200 / 1414)
        self.assertEqual(
            sum(int(t["limit48_sparse_high"]) - int(t["within48_sparse_high"]) for t in rows), 149
        )

    def test_side_mcse(self):
        samples = [
            r
            for r in rule.read("signals")
            if r["repeat"] == "14" and r["group"] == "paid" and r["stop"] == "48"
        ]
        (report,) = [
            r
            for r in rule.read("losses")
            if r["repeat"] == "14" and r["source"] == r["target"] == r["cohort"] == "all"
        ]
        for side in ("low", "high"):
            variance = 0.0
            delta = 0.0
            for r in samples:
                n = int(r["trials"])
                plus = int(r["new_" + side])
                minus = int(r["saved_" + side])
                change = (plus - minus) / n
                delta += change
                variance += (
                    plus * (1 - change) ** 2 + minus * (1 + change) ** 2 + (n - plus - minus) * change**2
                ) / (n * (n - 1))
            self.assertAlmostEqual(100 * math.sqrt(variance) / len(samples), float(report[side + "_mcse_pp"]))
            self.assertAlmostEqual(100 * delta / len(samples), float(report[side + "_delta_pp"]))

    def test_gap_and_protected_subsets(self):
        rows = [
            r
            for r in rule.read("signals")
            if r["repeat"] == "14" and r["group"] == "paid" and r["boards"] == "48"
        ]
        self.assertEqual(len(rows), 592)

        def aggregate(name):
            return [
                r
                for r in rule.read(name)
                if r["repeat"] == "14" and r["target"] == r["cohort"] == r["source"] == "all"
            ]

        for r in aggregate("balance"):
            sparse = r["group"] == "sparse"
            which = {"within48": "earlier", "limit48": "old", "risk48": "new", "score_only": "score"}[
                r["method"]
            ]
            side = "sparse_" + which if sparse else ("total" if which == "new" else which)
            key = "sparse" if sparse else "trials"
            delta = [
                (int(x[side + "_low"]) - int(x[side + "_high"]), int(x[key])) for x in rows if int(x[key])
            ]
            self.assertEqual(int(r["nonempty"]), len(delta))
            self.assertAlmostEqual(float(r["max_gap_pp"]), max(abs(d) * 100 / n for d, n in delta))
            baseline = "sparse_old" if sparse else "old"
            original = [
                abs(int(x[baseline + "_low"]) - int(x[baseline + "_high"])) for x in rows if int(x[key])
            ]
            comparison = [(d, prev) for (d, _), prev in zip(delta, original, strict=True)]
            self.assertEqual(int(r["smaller_gap"]), sum(abs(d) < prev for d, prev in comparison))
            self.assertEqual(int(r["larger_gap"]), sum(abs(d) > prev for d, prev in comparison))
            self.assertEqual(int(r["larger_lower"]), sum(d > prev for d, prev in comparison))
            self.assertEqual(int(r["larger_upper"]), sum(d < -prev for d, prev in comparison))
            self.assertAlmostEqual(
                float(r["pooled_gap_pp"]), 100 * abs(sum(d for d, n in delta)) / sum(n for d, n in delta)
            )
            self.assertAlmostEqual(
                float(r["mean_gap_pp"]), sum(100 * abs(d) / n for d, n in delta) / len(delta)
            )
        for method in ("limit48", "risk48"):
            bands = {r["band"]: r for r in aggregate("protection") if r["method"] == method}
            union = bands.pop("all")
            self.assertEqual(set(bands), {"unprotected", "quiet", "alert"})
            self.assertEqual(int(bands["alert"]["trials"]), sum(int(x["applied_true"]) for x in rows))
            self.assertEqual(int(union["trials"]), sum(int(x["sparse"]) for x in rows))
            for field in ("trials", "low", "high"):
                self.assertEqual(int(union[field]), sum(int(x[field]) for x in bands.values()))
            self.assertAlmostEqual(
                float(union["width_pp"]),
                sum(float(x["width_pp"]) * int(x["trials"]) for x in bands.values()) / int(union["trials"]),
            )

    def test_margins_and_risk_bands(self):
        rows = [
            r
            for r in rule.read("protection")
            if r["source"] == r["target"] == r["cohort"] == "all"
            and r["method"] == "risk48"
            and r["repeat"] == "14"
        ]
        data = {r["band"]: r for r in rows}
        avg = [float(data[b]["all_mean_risk"]) for b in ("unprotected", "quiet", "alert")]
        self.assertTrue(0 <= avg[0] < 0.02 <= avg[1] < 0.5 <= avg[2] <= 1.0)
        r = data["all"]
        (changes,) = [
            v
            for v in rule.read("changes")
            if v["repeat"] == "14" and v["source"] == "mixed" and v["group"] == "paid" and v["stop"] == "48"
        ]
        self.assertAlmostEqual(
            float(changes["width_pp"]) - float(changes["old_width_pp"]),
            float(r["all_lower_change_pp"]) + float(r["all_upper_change_pp"]),
        )
        for field in ("all_trials", "all_low_net", "all_high_net"):
            self.assertEqual(int(r[field]), sum(int(b[field]) for b in rows if b["band"] != "all"))

    def test_detector_totals(self):
        rows = [r for r in rule.read("signals") if r["repeat"] == "14" and r["group"] == "paid"]
        for r in rule.read("detector"):
            if r["repeat"] != "14" or r["source"] != "all":
                continue
            part = [x for x in rows if r["boards"] in ("all", x["boards"])]
            tp = sum(int(x["applied_true"]) for x in part)
            self.assertAlmostEqual(float(r["recall_pct"]), 100 * tp / sum(int(x["sparse"]) for x in part))
            self.assertAlmostEqual(float(r["precision_pct"]), 100 * tp / sum(int(x["applied"]) for x in part))

    def test_paired_goals(self):
        for field in ("all", "sparse"):
            results = {
                r["method"]: r
                for r in rule.read("balance")
                if r["repeat"] == "14"
                and r["target"] == r["cohort"] == r["source"] == "all"
                and r["group"] == field
            }
            for k in ("high", "coverage_pct") if field == "all" else ("max_gap_pp",):
                self.assertLess(float(results["risk48"][k]), float(results["limit48"][k]))
        for stop in ("all", "48"):
            (r,) = [
                r
                for r in rule.read("changes")
                if r["repeat"] == "14"
                and r["source"] == "mixed"
                and r["group"] == "paid"
                and r["stop"] == stop
            ]
            self.assertLess(float(r["excess_pp"]), float(r["old_excess_pp"]))
            self.assertLess(float(r["width_pp"]), float(r["old_width_pp"]))

        widths = {
            r["method"]: float(r["width_pp"])
            for r in rule.read("protection")
            if r["repeat"] == "14" and r["target"] == r["cohort"] == r["source"] == r["band"] == "all"
        }
        self.assertLess(widths["risk48"], widths["limit48"])

    def test_bounds_include_quiet_draws(self):
        signals = [r for r in rule.read("signals") if r["repeat"] == "14"]
        for r in rule.read("sparse"):
            if r["method"] != "risk48" or r["repeat"] != "14":
                continue
            if r["trials"] == "0":
                self.assertEqual((r["pooled_pct"], r["minimum_pct"], r["min_lower_pct"]), ("", "", ""))
                continue
            if r["source"] != "all":
                continue
            rows = [
                s
                for s in signals
                if r["group"] == s["group"] and r["stop"] in ("all", s["stop"]) and int(s["sparse"])
            ]
            self.assertEqual(int(r["nonempty"]), len(rows))
            self.assertEqual(int(r["trials"]), sum(int(s["sparse"]) for s in rows))
            self.assertEqual(int(r["hits"]), sum(int(s["sparse_new"]) for s in rows))

            def lower(s):
                family = 23 if s["source"] == "mix66" else 23 * 74
                n = int(s["sparse"])
                h = int(s["sparse_new"])
                z = NormalDist().inv_cdf(1 - 0.05 / family)
                return 100 * (h + z * z / 2 - z * math.sqrt(h * (1 - h / n) + z * z / 4)) / (n + z * z)

            self.assertAlmostEqual(float(r["min_lower_pct"]), min(map(lower, rows)))
            self.assertAlmostEqual(
                float(r["minimum_pct"]), min(100 * int(s["sparse_new"]) / int(s["sparse"]) for s in rows)
            )

    def test_split_sizes(self):
        rows = [
            r
            for r in rule.read("splits")
            if r["repeat"] == "14"
            and r["source"] == "all"
            and r["boards"] == "48"
            and r["method"] == "risk48"
        ]
        self.assertEqual(
            {r["split"]: int(r["cells"]) for r in rows},
            {"original": 192, "extra_odd": 200, "extra_even": 200},
        )
        self.assertEqual(
            sum(int(r["trials"]) for r in rows),
            sum(
                int(r["sparse"])
                for r in rule.read("signals")
                if r["repeat"] == "14" and r["group"] == "paid" and r["boards"] == "48"
            ),
        )

    def test_tables_from_standard_python(self):
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/risk48.py"),
            "--view",
            "changes",
            "--repeat",
            "14",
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
