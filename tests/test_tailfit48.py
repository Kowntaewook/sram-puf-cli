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
import recover48 as previous
import tailfit48 as rule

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
    def test_limits(self):
        # The 0.20 breakpoint changes the lower coefficient only.
        self.assertEqual(rule.margins(0.199, 0.5, 0.0, False, 1.0, 0.0), (0.75, 0.66))
        self.assertEqual(rule.margins(0.20, 0.5, 0.0, False, 1.0, 0.0), (0.50, 0.66))
        self.assertEqual(rule.margins(0.2, 4.0, 0.0, False, 1.0, 1.7), (1.7, 3.40))
        self.assertEqual(rule.margins(0.1, 0.1, 3.0, False, 1.0, 0.0)[0], 0.25)
        self.assertEqual(rule.margins(0.1, 0.1, -3.0, False, 1.0, 0.0)[1], 0.25)
        for q in (0.25, 0.8, 1.0, 1.5, 3.0):
            for pred in (-3.0, -0.2, 0.0, 1.01):
                self.assertEqual(
                    rule.margins(0.3, q, pred, True, 0.13, 0.0)[1],
                    previous.margins(48, pred, True, 0.13, 0.0)[1],
                )
        self.assertAlmostEqual(rule.margins(0.2, 1.0, 0.0, False, 1.0, 0.0)[1], 1.52)

    def test_measured_schedule(self):
        sizes, seed, t, rows = thin()
        out = rule.estimate(sizes, t, seed, rows)
        self.assertIsNotNone(out["upper_quantile_se"])
        old = previous.estimate(sizes, t, seed, rows)
        self.assertEqual(out["recover48_width_pp"], old["width_pp"])
        self.assertEqual(out["upper_alert"], old["upper_alert"])
        self.assertEqual(out["estimate_pct"], old["estimate_pct"])

    def test_schedule_and_input(self):
        sizes, seed, t, rows = thin()
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/tailfit48.py"),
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
        import tailfit48_design as design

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
                bank["tailfit48"][:, 0],
                [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                rtol=0,
                atol=1e-11,
            )
            frozen, ref = design.prior.predict(f, args, f.offsets[full], n, b, True)
            np.testing.assert_array_equal(ref[2], info[2])
            np.testing.assert_array_equal(frozen["recover48"], bank["recover48"])
            if live["upper_quantile_se"] is not None:
                self.assertAlmostEqual(live["upper_quantile_se"], info[7][0])
                if live["upper_buffer"]:
                    self.assertEqual(bank["tailfit48"][2, 0], bank["recover48"][2, 0])
            else:
                np.testing.assert_array_equal(bank["recover48"], bank["tailfit48"])
            self.assertEqual(bool(info[2][0]) if info[0][0] else None, live["upper_alert"])
            self.assertEqual(bool(info[3][0]), live["risk_score"] is not None)
            if live["risk_score"] is not None:
                self.assertAlmostEqual(live["offset_se"], info[5][0])
                self.assertEqual(live["upper_buffer"], info[4][0])
                self.assertAlmostEqual(live["estimate_pct"], bank["recall48"][0, 0])
                x = previous.features(sizes, rows, t, live["estimate_pct"])
                vx = design.prior.features(*args[1], f.sizes, args[0][0][0][0], f.offsets[full], n, b)[0]
                np.testing.assert_allclose(x, vx, rtol=0, atol=1.1e-8)
                self.assertAlmostEqual(
                    live["risk_score"],
                    1 / (1 + math.exp(-design.prior.evaluate(vx[None, :], *design.prior.packed(b, 1))[0])),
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

    def test_control_paths(self):
        import tailfit48_design as design

        rng = np.random.default_rng(570)
        f = design.Survey(rng.uniform(0.01, 13.0, (57, 36)), SIZES)
        bank, info = design.draw(f, np.arange(300), 24, 48, rng, True)
        new = bank["tailfit48"]
        old = bank["recover48"]
        self.assertTrue((new[1] >= old[1]).all())
        np.testing.assert_array_equal(new[1], bank["lower_only"][1])
        np.testing.assert_array_equal(old[2], bank["lower_only"][2])
        np.testing.assert_array_equal(new[2], bank["upper_only"][2])
        np.testing.assert_array_equal(old[1], bank["upper_only"][1])
        d = design.observed_counts(bank, info, f.truth)
        self.assertEqual(d["trials"], 300)
        self.assertEqual(d["protected_changed"], 0)

    def test_transition_labels(self):
        import tailfit48_design as design

        # First two are historical upper misses. Only the first is recovered.
        # The next two move out of coverage on opposite sides.
        pt = [2.0, 2.0, 4.0, 2.0]
        old = np.array([pt, [1.0, 1.0, 2.0, 1.0], [2.8, 2.7, 5.0, 4.0]])
        prev = old.copy()
        prev[2, :2] = 3.0
        new = np.array([pt, [1.0, 1.0, 3.1, 1.0], [3.2, 2.7, 5.0, 2.9]])
        bank = dict.fromkeys(design.CONTROLS, old)
        bank.update(recall48=prev, recover48=old, tailfit48=new)
        ones = np.ones(4)
        z = np.zeros(4)
        info = np.stack([ones, z, z, ones, z, z, z, z, old[1], old[2], [1, 2, 2, 2], [2.6, 3.1, 4, 2.0]])
        d = design.observed_counts(bank, info, 3.0)
        self.assertEqual(
            [d[k] for k in ("past", "past_restored", "past_sparse", "new_low", "new_high")], [2, 1, 1, 1, 1]
        )
        self.assertAlmostEqual(d["past_sampling_sum"], 0.3)
        self.assertAlmostEqual(d["past_reading_sum"], 1.7)
        self.assertEqual(d["quiet_hit"], 1)


class Reports(unittest.TestCase):
    def test_replayed_cost_and_point_errors(self):
        def match(view, fields):
            past = {
                (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop")): r
                for r in previous.read(view)
                if r["method"] == "recover48" and r["repeat"] == "9"
            }
            seen = {}
            for r in rule.read(view):
                k = (r["source"], r["scenario"], r["repeat"], r["target"], r.get("group"), r.get("stop"))
                if r["method"] == "recover48" and r["repeat"] == "9":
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
            if r["repeat"] == "10" and r["method"] == "tailfit48" and r["supported"] == "1"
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
            if r["repeat"] == "10" and r["source"] == "mixed" and r["group"] == "paid" and r["stop"] == "all"
        ]
        self.assertEqual(len(changes), 1)
        row = changes[0]
        self.assertEqual(int(row["cells"]), 1632)
        self.assertLess(float(row["width_pp"]), float(row["old_width_pp"]))
        self.assertEqual(int(row["missed"]), 0)

    def test_previous_excess_decomposition(self):
        # Single-side removals cost disjoint hits because both intervals contain the point.
        h = Counter()
        for r in previous.read("cells"):
            if r["repeat"] == "9" and r["group"] == "paid" and r["stop"] == "48" and r["supported"] == "1":
                h[r["method"]] += int(r["hits"])
        self.assertEqual(h["recover48"] - h["no_buffer"], 35772)
        self.assertEqual(h["recover48"] - h["no_floor"], 1805)
        self.assertEqual(h["no_buffer"] + h["no_floor"] - h["recover48"], 23525028)

    def test_recovered_upper_losses(self):
        (r,) = [
            r
            for r in rule.read("losses")
            if r["repeat"] == "9" and r["cohort"] == r["source"] == r["target"] == "all"
        ]
        self.assertEqual(
            [int(r[k]) for k in ("trials", "past", "past_sparse", "old_cut", "cut_old_hit")],
            [23680000, 54175, 40, 62781, 62780],
        )
        self.assertGreater(int(r["past_restored"]), 0)
        self.assertLess(int(r["total_high"]), int(r["old_high"]))
        delta = float(r["past_sampling_mean"]) + float(r["past_reading_mean"])
        self.assertGreater(delta, float(r["past_old_margin_mean"]))
        self.assertLess(delta, float(r["past_previous_margin_mean"]))
        self.assertEqual(
            int(r["past"]),
            sum(
                int(x["new_high"])
                for x in previous.read("signals")
                if x["group"] == "paid" and x["repeat"] == "9" and x["boards"] == "48"
            ),
        )

    def test_frozen_alerts_and_sparse_cells(self):
        def key(r):
            return tuple(r[k] for k in ("source", "scenario", "group", "target", "stop"))

        old = {key(r): r for r in previous.read("signals") if r["repeat"] == "9"}
        counts = Counter()
        for r in rule.read("signals"):
            self.assertEqual(r["applied"], r["before"])
            self.assertEqual(r["applied_true"], r["before_true"])
            self.assertEqual(r["protected_changed"], "0")
            for field in ("past_low_peak", "past_quantile_sum"):
                self.assertEqual(r[field] == "", r["boards"] != "48")
            if r["repeat"] == "9":
                a = old.pop(key(r))
                for k in ("trials", "sparse", "model", "applied", "applied_true", "protected"):
                    self.assertEqual(a[k], r[k])
                self.assertEqual(r["sparse_old"], a["sparse_new"])
                self.assertEqual(r["past"], a["new_high"])
            else:
                n = int(r["sparse"])
                if n:
                    counts[r["group"]] += 1
                    hits = int(r["sparse_new"])
                    self.assertEqual(int(r["quiet_hit"]) + int(r["flag_hit"]), hits)
                    self.assertEqual(hits + int(r["sparse_new_low"]) + int(r["sparse_new_high"]), n)
                    self.assertGreaterEqual(hits / n, 0.95)
                else:
                    self.assertEqual((r["source"], r["stop"]), ("legacy51", "48"))
        self.assertFalse(old)
        self.assertEqual(counts, {"stops": 1485, "paid": 1336})

    def test_bounds_include_quiet_draws(self):
        signals = [r for r in rule.read("signals") if r["repeat"] == "10"]
        for r in rule.read("sparse"):
            if r["method"] != "tailfit48" or r["repeat"] != "10":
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

    def test_detector_and_width(self):
        (row,) = [
            r
            for r in rule.read("detector")
            if r["repeat"] == "10" and r["boards"] == "48" and r["source"] == "all"
        ]
        for k in ("recall_pct", "precision_pct", "fpr_pct"):
            self.assertEqual(row["before_" + k], row["applied_" + k])
        self.assertAlmostEqual(
            float(row["applied_recall_pct"]), 100 * int(row["applied_true"]) / int(row["sparse"])
        )
        self.assertAlmostEqual(
            float(row["applied_precision_pct"]), 100 * int(row["applied_true"]) / int(row["applied"])
        )
        self.assertEqual(int(row["trials"]), 23680000)
        self.assertEqual(int(row["new_low"]) + int(row["new_high"]), int(row["lost"]))
        self.assertEqual(
            int(row["total_low"]) + int(row["total_high"]) - int(row["old_low"]) - int(row["old_high"]),
            -int(row["net"]),
        )
        for stop in ("all", "48"):
            (r,) = [
                r
                for r in rule.read("changes")
                if r["repeat"] == "10"
                and r["source"] == "mixed"
                and r["group"] == "paid"
                and r["stop"] == stop
            ]
            self.assertLess(float(r["excess_pp"]), float(r["old_excess_pp"]))
            self.assertLess(float(r["width_pp"]), float(r["old_width_pp"]))

    def test_split_sizes(self):
        rows = [
            r
            for r in rule.read("splits")
            if r["repeat"] == "10"
            and r["source"] == "all"
            and r["boards"] == "48"
            and r["method"] == "tailfit48"
        ]
        self.assertEqual(
            {r["split"]: int(r["cells"]) for r in rows},
            {"original": 192, "extra_fit": 200, "extra_outside": 200},
        )
        self.assertEqual(
            sum(int(r["trials"]) for r in rows),
            sum(
                int(r["sparse"])
                for r in rule.read("signals")
                if r["repeat"] == "10" and r["group"] == "paid" and r["boards"] == "48"
            ),
        )

    def test_tables_from_standard_python(self):
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/tailfit48.py"),
            "--view",
            "changes",
            "--repeat",
            "10",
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
