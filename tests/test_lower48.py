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
from test_tailfit48 import SIZES, thin

import flex48
import lower48 as rule
import risk48 as previous

try:
    import numba  # noqa: F401
    import numpy as np
except ImportError:
    np = None


class Live(unittest.TestCase):
    def test_lower_floor_and_cutoffs(self):
        for p in (0.0, 0.019999, 0.02, 0.499999, 0.5, 1.0):

            def margin(low, floor, p=p):
                return rule.margin(30, p, 0, 0, 1, 0, low, 1, 1, floor, [0] * 12, p >= 0.02)

            self.assertAlmostEqual(margin(0.1, 3.0), 0.57 * 3.0)
            self.assertAlmostEqual(margin(-1.0, 0.0), 0.08)
            step = 0.36 if p >= 0.02 else 0.60
            self.assertLessEqual(abs(margin(1.0, 0.0) - 1.0), step * 0.60 + 1e-12)

    def test_no_reference_or_zero_scale(self):
        # No short group contains two complete boards.
        for se in (0.0, 0.1):
            self.assertEqual(
                rule.contrasts([24, 24], [0] * 24 + [1] * 24, list(range(48)), [1] * 48, 24, se), (0.0,) * 12
            )

    def test_measured_schedule(self):
        sizes, seed, t, rows = thin()
        out = rule.estimate(sizes, t, seed, rows)
        old = previous.estimate(sizes, t, seed, rows)
        self.assertTrue(out["adjusted_margins"])
        self.assertEqual(out["risk48_width_pp"], old["width_pp"])
        for field in (
            "records",
            "upper_alert",
            "upper_pct",
            "upper_margin_pp",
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
            str(ROOT / "src/lower48.py"),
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
        import lower48_design as design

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
                bank["lower48"][:, 0],
                [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                rtol=0,
                atol=1e-11,
            )
            import risk48_design

            frozen, ref = risk48_design.predict(f, args, full, picks, col, n, b, True)
            np.testing.assert_array_equal(ref[1], info[1])
            np.testing.assert_array_equal(frozen["risk48"], bank["risk48"])
            self.assertEqual(bool(info[1][0]) if info[0][0] else None, live["upper_alert"])
            self.assertEqual(live["adjusted_margins"], b == 48 and bool(info[2][0]))
            if live["adjusted_margins"]:
                self.assertAlmostEqual(live["upper_quantile_se"], info[6][0])
                self.assertAlmostEqual(live["sides48_lower_floor_pp"], 0.75 * info[8][0])
                self.assertAlmostEqual(live["matched_se"], info[9][0])
                np.testing.assert_allclose(
                    design.vector.build(f, args[1], full, picks, col, n, info[7])[0],
                    rule.contrasts(
                        sizes,
                        [r["group"] for r in rows],
                        *zip(*(flex48.observe(r) for r in rows), strict=True),
                        n,
                        live["interval_se_pp"],
                    ),
                    rtol=0,
                    atol=1.01e-8,
                )
                self.assertEqual(live["upper_buffer"], info[3][0])
            else:
                np.testing.assert_array_equal(bank["lower48"], bank["risk48"])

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

    def test_restore_and_unchanged_upper(self):
        import lower48_design as d

        rng = np.random.default_rng(716)
        f = d.Survey(rng.uniform(0.1, 13.0, (57, 36)), SIZES)
        bank, info = d.draw(f, np.arange(500), 24, 48, rng, True)
        old = bank["risk48"]
        for name, rows in bank.items():
            np.testing.assert_array_equal(rows[0], old[0])
            if name != "limit48":
                np.testing.assert_array_equal(rows[2], old[2])
        np.testing.assert_array_equal(bank["restore"][1], bank["limit48"][1])
        guard = info[3].astype(bool)
        quiet = guard & ~info[1].astype(bool)
        for name, take in (("quiet_restore", quiet), ("free_restore", ~guard)):
            np.testing.assert_array_equal(bank[name][1], np.where(take, bank["limit48"][1], old[1]))
        self.assertEqual(d.observed_counts(bank, info, f.truth)["trials"], 500)
        bank["lower48"][2, 0] += 0.01
        with self.assertRaises(ArithmeticError):
            d.observed_counts(bank, info, f.truth)

    def test_gradient_with_active_tail_penalty(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        import lower48_fit as fit

        rng = np.random.default_rng(773)
        x = rng.normal(0, 0.1, (26, 480))
        x[0] = 24
        x[1] = rng.choice([0.01, 0.14, 0.55], 480)
        x[6:8] = 0.5
        x[8] = rng.uniform(-0.56, -0.34, 480)
        x[9] = 0.1
        x[10] = 0
        x[11] = rng.integers(0, 4, 480)
        x[12] = 0

        def check(fun, w0, **kw):
            w = rng.normal(0, 0.01, w0.size)
            value, g = fun(w)
            for v in rng.normal(size=(6, w.size)):
                v /= np.linalg.norm(v)
                eps = 1e-6
                numeric = (fun(w + v * eps)[0] - fun(w - v * eps)[0]) / (2 * eps)
                np.testing.assert_allclose(numeric, g @ v, rtol=2e-6, atol=1e-5)
            return SimpleNamespace(x=w, fun=value, nit=0)

        with patch.object(fit, "minimize", check), patch("builtins.print"):
            for mode in (True, False):
                fit.optimize(x, np.arange(480) % 4, mode)


class Reports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = rule.read("conditions")
        cls.fresh = [r for r in cls.rows if r["repeat"] == "15"]
        cls.signals = rule.read("signals")

    @staticmethod
    def key(r):
        return r["source"], r["scenario"], r["target"]

    @staticmethod
    def gap(r, m):
        return abs(int(r[m + "_sparse_low"]) - int(r[m + "_sparse_high"]))

    @staticmethod
    def select(view, **filters):
        [row] = [r for r in rule.read(view) if all(r[k] == str(v) for k, v in filters.items())]
        return row

    def test_frozen_artifacts(self):
        import hashlib

        for line in (ROOT / "validation/lower48.sha256").read_text().splitlines():
            digest, path = line.split()
            self.assertEqual(hashlib.sha256((ROOT / path).read_bytes()).hexdigest(), digest, path)

    def test_exact_replay_and_pairing(self):
        for view, n in (("cost", 1504), ("cells", 8450)):

            def key(r):
                return self.key(r) + (r["repeat"], r.get("group"), r.get("stop"))

            archive = {
                key(r): r for r in previous.read(view) if r["repeat"] == "14" and r["method"] == "risk48"
            }
            by = {}
            for r in rule.read(view):
                item = by.setdefault(key(r), {})
                self.assertNotIn(r["method"], item)
                item[r["method"]] = r
                if r["repeat"] == "14" and r["method"] == "risk48":
                    self.assertEqual(r, archive.pop(key(r)))
            self.assertFalse(archive)
            self.assertEqual(len(by), n)
            for bank in by.values():
                old = bank["risk48"]
                new = bank["lower48"]
                if view == "cost":
                    self.assertLessEqual(int(new["peak"]), 48)
                    self.assertEqual(dict(old, method="lower48"), new)
                else:
                    for f in (
                        "supported",
                        "rmse_pp",
                        "bias_pp",
                        "abs_bias_pp",
                        "truth_pct",
                        "family",
                        "trials",
                    ):
                        self.assertEqual(old[f], new[f])
                    if new["group"] != "natural" and new["stop"] != "48":
                        self.assertEqual(dict(old, method="lower48"), new)

    def test_stop_coverage_and_bounds(self):
        counts = Counter()
        for r in rule.read("cells"):
            if r["repeat"] != "15" or r["method"] != "lower48" or r["supported"] != "1":
                continue
            counts[r["group"]] += 1
            n = int(r["trials"])
            self.assertEqual(n, 20000 if r["group"] == "natural" else 40000)
            p = float(r["low_pct"]) / 100
            self.assertAlmostEqual(100 * int(r["hits"]) / n, float(r["coverage_pct"]))
            self.assertGreaterEqual(float(r["coverage_pct"]), 95.0)
            self.assertAlmostEqual(
                (int(r["hits"]) - p * n) / math.sqrt(n * p * (1 - p)),
                NormalDist().inv_cdf(1 - 0.05 / int(r["family"])),
            )
        self.assertEqual(counts, {"paid": 1640, "stops": 1789, "natural": 752})

    def test_sparse_unalerted_included(self):
        for g in ("paid", "stops"):
            totals = 0
            for r in self.signals:
                if r["repeat"] != "15" or r["group"] != g or not int(r["sparse"]):
                    continue
                n = int(r["sparse"])
                h = n - int(r["lower48_sparse_low"]) - int(r["lower48_sparse_high"])
                self.assertGreaterEqual(h * 100, 95 * n)
                totals += 1
            self.assertEqual(totals, 1336 if g == "paid" else 1485)
        for r in rule.read("sparse"):
            if r["repeat"] != "15" or r["method"] != "lower48":
                continue
            if r["nonempty"] == "0":
                self.assertEqual(
                    (r["minimum_pct"], r["min_lower_pct"], r["pooled_pct"], r["width_pp"]), ("", "", "", "")
                )
                continue
            if r["source"] != "all":
                continue
            cells = [
                s
                for s in self.signals
                if s["repeat"] == "15"
                and s["group"] == r["group"]
                and r["stop"] in ("all", s["stop"])
                and int(s["sparse"])
            ]
            self.assertEqual(sum(int(s["sparse"]) for s in cells), int(r["trials"]))

            def lower(s):
                n = int(s["sparse"])
                h = n - int(s["lower48_sparse_low"]) - int(s["lower48_sparse_high"])
                z = NormalDist().inv_cdf(1 - 0.05 / (23 if s["source"] == "mix66" else 23 * 74))
                return 100 * (h + z * z / 2 - z * math.sqrt(h * (1 - h / n) + z * z / 4)) / (n + z * z)

            self.assertAlmostEqual(min(map(lower, cells)), float(r["min_lower_pct"]))

    def test_detector_and_upper(self):
        for r in self.signals:
            for label in ("high", "sparse_high"):
                self.assertEqual(r["risk48_" + label], r["lower48_" + label])
            if r["boards"] == "48":
                self.assertEqual(r["alert_all"], r["applied"])
                self.assertEqual(r["alert_sparse"], r["applied_true"])
        for repeat in ("14", "15"):
            for b in ("24", "30", "36", "48"):
                active = [
                    r
                    for r in self.signals
                    if r["repeat"] == repeat and r["group"] == "paid" and r["boards"] == b
                ]
                d = self.select("detector", repeat=repeat, source="all", boards=b)
                for k in ("sparse", "applied", "applied_true", "trials"):
                    self.assertEqual(sum(int(r[k]) for r in active), int(d[k]))
                if int(d["applied"]):
                    self.assertAlmostEqual(
                        float(d["precision_pct"]), 100 * int(d["applied_true"]) / int(d["applied"])
                    )
                self.assertAlmostEqual(
                    float(d["recall_pct"]), 100 * int(d["applied_true"]) / int(d["sparse"])
                )

    def test_historical_lower_losses(self):
        r = self.select("losses", repeat=14, subset="all")
        self.assertEqual(
            [int(r[k]) for k in ("trials", "past", "past_saved", "historical_net", "upper_net_vs_limit")],
            [23680000, 24974, 13315, 11659, -6150],
        )
        error = float(r["past_sampling_mean_pp"]) + float(r["past_reading_mean_pp"])
        self.assertLessEqual(error, float(r["past_base_margin_mean_pp"]))
        self.assertGreater(error, float(r["past_old_margin_mean_pp"]))
        for band, net in zip(("unprotected", "quiet", "alert"), (12185, -516, -10), strict=True):
            b = self.select("protection", repeat=14, subset="all", band=band)
            self.assertEqual(int(b["past"]) - int(b["past_saved"]), net)

    def test_cohort_was_selected_before_stream_15(self):
        past = [r for r in previous.read("conditions") if r["repeat"] == "14" and int(r["sparse"])]
        cohort = {self.key(r) for r in past if self.gap(r, "risk48") > self.gap(r, "limit48")}
        self.assertEqual(len(cohort), 97)
        for rep in ("14", "15"):
            sparse = [r for r in self.rows if r["repeat"] == rep and int(r["sparse"])]
            self.assertEqual(len(sparse), 296)
            self.assertEqual({self.key(r) for r in sparse if r["subset"] in ("lower61", "upper36")}, cohort)
            for subset, rows in (
                ("worse97", [r for r in sparse if self.key(r) in cohort]),
                ("other199", [r for r in sparse if self.key(r) not in cohort]),
            ):
                hist = self.select("history", repeat=rep, subset=subset, method="lower48")
                self.assertAlmostEqual(
                    float(hist["mean_gap_pp"]),
                    sum(100 * self.gap(r, "lower48") / int(r["sparse"]) for r in rows) / len(rows),
                )
                for relation, op in (("better", int.__lt__), ("worse", int.__gt__), ("equal", int.__eq__)):
                    self.assertEqual(
                        int(hist[relation + "_vs_risk48"]),
                        sum(op(self.gap(r, "lower48"), self.gap(r, "risk48")) for r in rows),
                    )
        original = self.select("mechanism", repeat=14, subset="worse97")
        self.assertEqual(
            [
                int(original[k])
                for k in (
                    "increases",
                    "one",
                    "two",
                    "flipped",
                    "from_tie",
                    "lower_only_worse",
                    "upper_only_worse",
                    "both_worse",
                )
            ],
            [97, 54, 23, 8, 25, 70, 46, 22],
        )

    def test_fresh_endpoints_and_width(self):
        self.assertEqual(len(self.fresh), 592)
        self.assertEqual(sum(int(r["trials"]) for r in self.fresh), 23680000)

        def total(k):
            return sum(int(r[k]) for r in self.fresh)

        self.assertEqual(total("lower48_low") - total("risk48_low"), total("lost") - total("gained"))
        self.assertEqual(total("lower48_high"), total("risk48_high"))
        self.assertLess(total("lower48_high"), total("limit48_high"))
        self.assertLess(total("lower48_low"), total("risk48_low"))
        self.assertLess(
            sum(float(r["lower48_width_pp"]) for r in self.fresh),
            sum(float(r["risk48_width_pp"]) for r in self.fresh),
        )
        changes = self.select("changes", repeat=15, source="mixed", stop=48, group="paid")
        self.assertAlmostEqual(
            (total("gained") - total("lost")) / 236800,
            float(changes["excess_pp"]) - float(changes["old_excess_pp"]),
        )

    def test_tables_without_dependencies(self):
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/lower48.py"),
            "--view",
            "history",
            "--repeat",
            "15",
            "--subset",
            "worse97",
            "--method",
            "lower48",
            "--format",
            "json",
        ]
        [row] = json.loads(subprocess.check_output(cmd))
        self.assertEqual(int(row["nonempty"]), 97)


if __name__ == "__main__":
    unittest.main()
