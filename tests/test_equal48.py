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

import equal48 as rule
import flex48
import lower48 as previous

try:
    import numba  # noqa: F401
    import numpy as np
except ImportError:
    np = None


class Live(unittest.TestCase):
    def test_two_policy_bounds(self):
        for mode in rule.MODES:
            for protected in (True, False):
                lo, hi = rule.margins(mode, [-4] * 4, 0.1, 0.1, 1.0, 3.0, protected)
                self.assertAlmostEqual(lo, 0.57 * 3)
                self.assertAlmostEqual(hi, 0.06)
                lo, hi = rule.margins(mode, [4] * 4, 1.0, 1.0, 1.0, 0.0, protected)
                self.assertAlmostEqual(lo, 1 + 0.42 * (0.32 if protected else 0.55))
                self.assertAlmostEqual(hi, 1 + 0.42 * (1.1 if protected else 0.65))

    def test_compact_cli(self):
        sizes, seed, t, rows = thin()
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/equal48.py"),
            "--sizes",
            *map(str, sizes),
            "--seed",
            str(seed),
            "--target",
            str(t),
            "--mode",
            "compact",
            "--input",
            "-",
        ]
        out = json.loads(subprocess.check_output(cmd, input=json.dumps(rows).encode()))
        self.assertEqual(out, rule.estimate(sizes, t, seed, rows, mode="compact"))
        self.assertEqual(out["mode"], "compact")
        self.assertEqual(rule.estimate(sizes, t, seed, rows)["mode"], "equal48")
        with self.assertRaises(ValueError):
            rule.estimate(sizes, t, seed, rows, mode="bad")

    def test_measured_schedule(self):
        sizes, seed, t, rows = thin()
        out = rule.estimate(sizes, t, seed, rows)
        old = previous.estimate(sizes, t, seed, rows)
        self.assertTrue(out["adjusted_margins"])
        self.assertEqual(out["lower48_width_pp"], old["width_pp"])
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
            str(ROOT / "src/equal48.py"),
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
        import equal48_design as design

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
                bank["equal48"][:, 0],
                [live[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                rtol=0,
                atol=1e-11,
            )
            compact = rule.estimate(sizes, t, seed, rows, mode="compact")
            np.testing.assert_allclose(
                bank["compact"][:, 0],
                [compact[k] for k in ("estimate_pct", "lower_pct", "upper_pct")],
                rtol=0,
                atol=1e-11,
            )
            import lower48_design

            frozen, ref = lower48_design.predict(f, args, full, picks, col, n, b, True)
            np.testing.assert_array_equal(ref[1], info[1])
            np.testing.assert_array_equal(frozen["lower48"], bank["lower48"])
            self.assertEqual(bool(info[1][0]) if info[0][0] else None, live["upper_alert"])
            self.assertEqual(live["adjusted_margins"], b == 48 and bool(info[2][0]))
            if live["adjusted_margins"]:
                self.assertAlmostEqual(live["upper_quantile_se"], info[6][0])
                self.assertAlmostEqual(live["sides48_lower_floor_pp"], 0.75 * info[8][0])
                self.assertAlmostEqual(live["matched_se"], info[9][0])
                np.testing.assert_allclose(
                    design.prior.vector.build(f, args[1], full, picks, col, n, info[7])[0],
                    previous.contrasts(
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
                np.testing.assert_array_equal(bank["lower48"], bank["equal48"])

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

    def test_controls(self):
        import equal48_design as d

        rng = np.random.default_rng(716)
        f = d.Survey(rng.uniform(0.1, 13.0, (57, 36)), SIZES)
        bank, info = d.draw(f, np.arange(500), 24, 48, rng, True)
        old = bank["lower48"]
        for mode, lo, hi in (
            ("equal48", "low_only", "high_only"),
            ("compact", "compact_low", "compact_high"),
        ):
            np.testing.assert_array_equal(bank[mode][0], old[0])
            np.testing.assert_array_equal(bank[lo][1], bank[mode][1])
            np.testing.assert_array_equal(bank[lo][2], old[2])
            np.testing.assert_array_equal(bank[hi][1], old[1])
            np.testing.assert_array_equal(bank[hi][2], bank[mode][2])
        self.assertEqual(d.observed_counts(bank, info, f.truth)["trials"], 500)
        bank["equal48"][0, 0] += 0.01
        with self.assertRaises(ArithmeticError):
            d.observed_counts(bank, info, f.truth)

    def test_offset_threshold(self):
        from equal48_fit import threshold

        self.assertAlmostEqual(threshold(np.array([0.015, 0.08, 0.18, 0.24]), 2), 0.13)
        with self.assertRaises(ValueError):
            threshold(np.array([1, 2, 3]), 0)
        with self.assertRaises(ValueError):
            threshold(np.array([-np.inf, 2, 3]), 2)

    def test_gradient_with_active_tail_penalty(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        import equal48_fit as fit

        rng = np.random.default_rng(773)
        x = rng.normal(0, 0.1, (57, 480))
        x[0] = 24
        x[1] = rng.choice([0.01, 0.14, 0.55], 480)
        x[6:8] = 0.5
        x[8] = rng.uniform(0.34, 0.56, 480) * rng.choice([-1, 1], 480)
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
            fit.optimize(x, np.arange(480) % 4)


class Reports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = rule.read("conditions")
        cls.fresh = [r for r in cls.rows if r["repeat"] == "16"]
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

        for line in (ROOT / "validation/equal48.sha256").read_text().splitlines():
            digest, path = line.split()
            self.assertEqual(hashlib.sha256((ROOT / path).read_bytes()).hexdigest(), digest, path)

    def test_exact_replay_and_pairing(self):
        for view, n in (("cost", 1504), ("cells", 8450)):

            def key(r):
                return self.key(r) + (r["repeat"], r.get("group"), r.get("stop"))

            archive = {
                key(r): r for r in previous.read(view) if r["repeat"] == "15" and r["method"] == "lower48"
            }
            by = {}
            for r in rule.read(view):
                item = by.setdefault(key(r), {})
                self.assertNotIn(r["method"], item)
                item[r["method"]] = r
                if r["repeat"] == "15" and r["method"] == "lower48":
                    self.assertEqual(r, archive.pop(key(r)))
            self.assertFalse(archive)
            self.assertEqual(len(by), n)
            for bank in by.values():
                old = bank["lower48"]
                for mode in rule.MODES:
                    new = bank[mode]
                    if view == "cost":
                        self.assertLessEqual(int(new["peak"]), 48)
                        self.assertEqual(dict(old, method=mode), new)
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
                            self.assertEqual(dict(old, method=mode), new)

    def test_stop_coverage_and_bounds(self):
        for mode in rule.MODES:
            counts = Counter()
            for r in rule.read("cells"):
                if r["repeat"] != "16" or r["method"] != mode or r["supported"] != "1":
                    continue
                counts[r["group"]] += 1
                n = int(r["trials"])
                self.assertEqual(n, 20000 if r["group"] == "natural" else 40000)
                p = float(r["low_pct"]) / 100
                self.assertAlmostEqual(100 * int(r["hits"]) / n, float(r["coverage_pct"]))
                self.assertGreaterEqual(float(r["coverage_pct"]), 95.0)
                self.assertGreaterEqual(p, 0.95)
                self.assertAlmostEqual(
                    (int(r["hits"]) - p * n) / math.sqrt(n * p * (1 - p)),
                    NormalDist().inv_cdf(1 - 0.05 / int(r["family"])),
                )
            self.assertEqual(counts, {"paid": 1640, "stops": 1789, "natural": 752})

    def test_sparse_unalerted_included(self):
        for mode in rule.MODES:
            for g in ("paid", "stops"):
                totals = 0
                for r in self.signals:
                    if r["repeat"] != "16" or r["group"] != g or not int(r["sparse"]):
                        continue
                    n = int(r["sparse"])
                    h = n - int(r[mode + "_sparse_low"]) - int(r[mode + "_sparse_high"])
                    self.assertGreaterEqual(h * 100, 95 * n)
                    totals += 1
                self.assertEqual(totals, 1336 if g == "paid" else 1485)
            for r in rule.read("sparse"):
                if r["repeat"] != "16" or r["method"] != mode:
                    continue
                if r["nonempty"] == "0":
                    self.assertEqual(
                        (r["minimum_pct"], r["min_lower_pct"], r["pooled_pct"], r["width_pp"]),
                        ("", "", "", ""),
                    )
                    continue
                if r["source"] != "all":
                    continue
                cells = [
                    s
                    for s in self.signals
                    if s["repeat"] == "16"
                    and s["group"] == r["group"]
                    and r["stop"] in ("all", s["stop"])
                    and int(s["sparse"])
                ]
                self.assertEqual(sum(int(s["sparse"]) for s in cells), int(r["trials"]))

                def lower(s, mode=mode):
                    n = int(s["sparse"])
                    h = n - int(s[mode + "_sparse_low"]) - int(s[mode + "_sparse_high"])
                    z = NormalDist().inv_cdf(1 - 0.05 / (23 if s["source"] == "mix66" else 23 * 74))
                    return 100 * (h + z * z / 2 - z * math.sqrt(h * (1 - h / n) + z * z / 4)) / (n + z * z)

                self.assertGreaterEqual(float(r["min_lower_pct"]), 95.0)
                self.assertAlmostEqual(min(map(lower, cells)), float(r["min_lower_pct"]))

    def test_detector_and_one_endpoint_controls(self):
        for r in self.signals:
            for mode, checks in (
                ("equal48", ("low_only", "high_only")),
                ("compact", ("compact_low", "compact_high")),
            ):
                for suffix in ("_", "_sparse_"):
                    for i, side in enumerate(("low", "high")):
                        self.assertEqual(r[mode + suffix + side], r[checks[i] + suffix + side])
                        self.assertEqual(r["lower48" + suffix + side], r[checks[1 - i] + suffix + side])
            if r["boards"] == "48":
                self.assertEqual(r["alert_all"], r["applied"])
                self.assertEqual(r["alert_sparse"], r["applied_true"])
        for repeat in ("15", "16"):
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

    def test_cohort_was_selected_before_stream_16(self):
        past = [r for r in previous.read("conditions") if r["repeat"] == "15" and int(r["sparse"])]
        cohort = {self.key(r) for r in past if self.gap(r, "lower48") > self.gap(r, "risk48")}
        self.assertEqual(len(cohort), 101)
        for rep in ("15", "16"):
            sparse = [r for r in self.rows if r["repeat"] == rep and int(r["sparse"])]
            self.assertEqual(len(sparse), 296)
            self.assertEqual({self.key(r) for r in sparse if r["subset"] in ("lower49", "upper52")}, cohort)
            for subset, rows in (
                ("worse101", [r for r in sparse if self.key(r) in cohort]),
                ("other195", [r for r in sparse if self.key(r) not in cohort]),
            ):
                for mode in rule.MODES:
                    hist = self.select("history", repeat=rep, subset=subset, method=mode)
                    self.assertAlmostEqual(
                        float(hist["mean_gap_pp"]),
                        sum(100 * self.gap(r, mode) / int(r["sparse"]) for r in rows) / len(rows),
                    )
                    for relation, op in (
                        ("better", int.__lt__),
                        ("worse", int.__gt__),
                        ("equal", int.__eq__),
                    ):
                        self.assertEqual(
                            int(hist[relation + "_vs_lower48"]),
                            sum(op(self.gap(r, mode), self.gap(r, "lower48")) for r in rows),
                        )
        original = self.select("mechanism", repeat=15, subset="worse101")
        self.assertEqual(
            [int(original[k]) for k in ("increases", "one", "two", "same_direction", "from_tie", "flipped")],
            [101, 73, 20, 75, 25, 1],
        )
        for subset, delta in (("lower49", 70), ("upper52", -76)):
            rows = [
                r
                for r in past
                if self.key(r) in cohort
                and (int(r["lower48_sparse_low"]) > int(r["lower48_sparse_high"])) == (delta > 0)
            ]
            self.assertEqual(
                sum(int(r["lower48_sparse_low"]) - int(r["risk48_sparse_low"]) for r in rows), delta
            )
            self.assertEqual(
                {r["subset"] for r in self.rows if self.key(r) in {self.key(v) for v in rows}}, {subset}
            )

    def test_original_maximum_and_terms(self):
        old = [r for r in self.rows if r["repeat"] == "15"]
        worst = max(old, key=lambda r: float(r["lower48_gap_pp"]))
        self.assertEqual(self.key(worst), ("legacy51", "new_47", "0.2"))
        self.assertEqual(float(worst["lower48_gap_pp"]), 1.355)
        self.assertEqual(
            [int(worst[k]) for k in ("risk48_low", "lower48_low", "risk48_high", "lower48_high", "sparse")],
            [60, 47, 589, 589, 0],
        )
        for subset in ("new_47", "new_50"):
            r = self.select("mechanism", repeat=15, subset=subset)
            for side in ("low", "high"):
                sampling, reading, margin = [
                    float(r[side + "_" + k + "_mean_pp"]) for k in ("sampling", "reading", "margin")
                ]
                self.assertGreater(sampling + reading, margin)

    def test_fresh_paired_totals_and_tradeoff(self):
        self.assertEqual(len(self.fresh), 592)

        def total(key):
            return sum(int(r[key]) for r in self.fresh)

        n = total("trials")
        self.assertEqual(n, 23680000)
        for mode in rule.MODES:
            changes = self.select("changes", repeat=16, source="mixed", stop=48, group="paid", method=mode)
            loss = self.select("losses", repeat=16, subset="all", method=mode)
            delta = 0
            for side in ("low", "high"):
                net = total(mode + "_" + side) - total("lower48_" + side)
                self.assertEqual(net, total(mode + "_lost_" + side) - total(mode + "_saved_" + side))
                self.assertEqual(net, int(loss["net_" + side]))
                delta += net
            self.assertAlmostEqual(
                -100 * delta / n, float(changes["excess_pp"]) - float(changes["old_excess_pp"])
            )
            self.assertLess(float(changes["width_pp"]), float(changes["old_width_pp"]))
            self.assertLess(self.maximum("all", mode), self.maximum("all", "lower48"))
            if mode == "equal48":
                for side in ("low", "high"):
                    self.assertLessEqual(total(mode + "_" + side), total("lower48_" + side))
            else:
                for side in ("low", "high"):
                    self.assertLess(total(mode + "_" + side), total("limit48_" + side))
                self.assertLess(total(mode + "_low"), total("risk48_low"))
                self.assertGreater(delta, 0)

    def maximum(self, group, mode):
        r = self.select("balance", repeat=16, subset="all", group=group, method=mode)
        return float(r["max_gap_pp"])

    def test_sparse_maximum_and_turnover(self):
        for mode in ("lower48", *rule.MODES):
            worst = max(
                (r for r in self.fresh if int(r["sparse"])),
                key=lambda r: self.gap(r, mode) / int(r["sparse"]),
            )
            self.assertEqual(self.key(worst), ("mix57", "new_32", "0.5"))
            self.assertEqual(int(worst["sparse"]), 1224)
            self.assertEqual([int(worst[mode + "_sparse_" + s]) for s in ("low", "high")], [11, 3])
            self.assertAlmostEqual(self.maximum("sparse", mode), 100 * 8 / 1224)
        [row] = [
            r
            for r in self.signals
            if self.key(r) == ("mix57", "new_32", "0.5")
            and r["repeat"] == "16"
            and r["group"] == "paid"
            and r["boards"] == "48"
        ]
        for mode in rule.MODES:
            self.assertEqual(
                [
                    int(row[mode + "_sparse_" + s])
                    for s in ("saved_low", "lost_low", "saved_high", "lost_high")
                ],
                [1, 1, 0, 0],
            )

    # Separate exploratory hypotheses. The frozen plan requires reporting this
    # maximum. Both strict decreases fail on stream 16, as documented in #3.
    @unittest.expectedFailure
    def test_equal48_strictly_reduces_sparse_maximum(self):
        self.assertLess(self.maximum("sparse", "equal48"), self.maximum("sparse", "lower48"))

    @unittest.expectedFailure
    def test_compact_strictly_reduces_sparse_maximum(self):
        self.assertLess(self.maximum("sparse", "compact"), self.maximum("sparse", "lower48"))

    def test_tables_without_dependencies(self):
        cmd = [
            sys.executable,
            "-BS",
            str(ROOT / "src/equal48.py"),
            "--view",
            "history",
            "--repeat",
            "16",
            "--subset",
            "worse101",
            "--method",
            "equal48",
            "--format",
            "json",
        ]
        [row] = json.loads(subprocess.check_output(cmd))
        self.assertEqual(int(row["nonempty"]), 101)


if __name__ == "__main__":
    unittest.main()
