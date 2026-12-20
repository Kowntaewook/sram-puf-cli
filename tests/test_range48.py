"""Contracts for conditional uncertainty, paired baselines, recalibration and the live CLI."""

import json
import subprocess
import sys
import unittest
from math import isfinite
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import center48
import joint48_method
import range48_design as design
import range48_external as rule
import range48_follow as follow
import range48_report as report
from residual48_study import lower
from robust48_design import DOUBLE_NAMES, ESTABLISHED, KNOWN

try:
    import numpy as np

    from pool48_batch import refits
    from range48_batch import predictions
    from range48_pilot import FOLDS, jobs
    from robust48_batch import predictions as previous
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args):
    return json.loads(
        subprocess.check_output(
            [sys.executable, "-BS", "src/range48.py", "--format", "json", *args], cwd=ROOT, text=True
        )
    )


class RangeStudy(unittest.TestCase):
    @unittest.skipIf(np is None, "Numerical replay dependencies")
    def test_live_and_batch(self):
        rng = np.random.default_rng(23300110)
        for t, n in joint48_method.PREFIX.items():
            for k in [24, 36, 48]:
                # Reached triples alone determine the stop. Remaining pair scores vary independently.
                z = np.full(k, 3.0)
                if k == 36:
                    z[:24] = np.tile([0, 11 * t], 12)
                    z[24:] = 5.5 * t
                if k == 48:
                    z[:36] = np.tile([0, 10], 18)
                y = rng.uniform(0.1, 10, (n, 36))
                schedule = center48.plan(345, t, 543)
                boot = center48.rule.boot
                for j in range(min(n, k)):
                    index = boot.INDEX[tuple(sorted(v - 1 for v in schedule[j]["triple"]))]
                    y[j, list(boot.TRIPLE_PAIRS[index])] = z[j]
                data = {
                    "prefix": [
                        {"pairs_pct": r.tolist(), "triple": schedule[j]["triple"], "mismatches": 0}
                        for j, r in enumerate(y)
                    ],
                    "continuation_pct": z[n:].tolist(),
                }
                row = rule.calculate(data, 345, t, k)
                bank = predictions(y.mean(1)[None, :], z[None, :], 345, t, k)
                point, mid, h = bank["range"]
                self.assertAlmostEqual(row["verification_pct"], point[0], places=11)
                self.assertAlmostEqual(row["conditional_center_pct"], mid[0])
                self.assertAlmostEqual(row["width_pp"], 2 * h[0])
                self.assertAlmostEqual(row["interval_shift_pp"], mid[0] - point[0])
                self.assertAlmostEqual(row["change_from_robust_pp"], point[0] - row["robust_pct"])
                self.assertLessEqual(abs(row["change_from_robust_pp"]), rule.CAP + 1e-12)
                self.assertEqual(row["union_boards"], max(n, k))
                self.assertEqual(row["records"], 9 * n + 3 * max(0, k - n))
                self.assertAlmostEqual(mid[0], bank["robust"][1][0])
                self.assertAlmostEqual(h[0], bank["robust"][2][0] - rule.TRIM.get((t, k), 0))
                alt = rule.balanced(data, 345, t, k)
                adjusted, center, half = follow.predictions(y.mean(1)[None, :], z[None, :], 345, t, k)[
                    "balanced"
                ]
                fraction = 1 / 3 if (t, k) == (0.5, 48) else 0.5
                self.assertAlmostEqual(alt["verification_pct"], adjusted[0], places=11)
                self.assertAlmostEqual(alt["change_from_robust_pp"], fraction * row["change_from_robust_pp"])
                self.assertAlmostEqual(alt["interval_shift_pp"], center[0] - adjusted[0])
                self.assertAlmostEqual(half[0], h[0])
                for field in ("width_pp", "upper_pct", "lower_pct", "records", "union_boards"):
                    self.assertEqual(alt[field], row[field])
                if (t, k) not in rule.COMMON:
                    self.assertEqual(row["change_from_robust_pp"], 0.0)

    @unittest.skipIf(np is None, "Numerical replay dependencies")
    def test_omission_control_and_parameters(self):
        self.assertEqual(set(rule.parameters()), {(*f, t, k) for f in FOLDS for t, k in rule.COMMON})
        rng = np.random.default_rng(23300414)
        for j, (scheme, c) in enumerate(FOLDS[1:]):
            t, k = rule.COMMON[j % len(rule.COMMON)]
            y = rng.random((11, joint48_method.PREFIX[t])) * 8
            # The upstream permutation estimator requires the stated stop to be reachable.
            z = np.full((11, k), 3.0)
            if k == 36:
                z[:, :24] = np.tile([0, 11 * t], 12)
                z[:, 24:] = 5.5 * t
            if k == 48:
                z[:, :36] = np.tile([0, 10], 18)
            opts = {scheme: refits()[scheme, c, t, k]}
            before = previous(y, z, 325, t, k, opts, omitted=c, followup=True)
            after = predictions(y, z, 325, t, k, opts, omitted=c)
            for a, b in zip(before["nested_" + scheme], after["robust_" + scheme], strict=True):
                np.testing.assert_array_equal(a, b)
            self.assertTrue(
                np.all(
                    np.abs(after["range_" + scheme][0] - before["nested_" + scheme][0]) <= rule.CAP + 1e-12
                )
            )

    @unittest.skipIf(np is None, "Numerical replay dependencies")
    def test_direct_training_exclusions(self):
        f = np.repeat([0.05, 2.2, 3.1, 7.0, 10.0], 69)
        ids = np.arange(len(f))
        tasks = list(jobs([(f, ids), (f, ids)]))
        self.assertEqual(len(tasks), 134)
        names = {t[0] for t in tasks if isinstance(t[0], str)}
        self.assertEqual(names, set(ESTABLISHED) - set(KNOWN))
        for c in design.ADDED:
            x, y = design.matched([(f, ids), (f[::-1], ids)], c)
            np.testing.assert_array_equal(x[1], y[1])

    def test_history(self):
        rows = report.read("history")
        self.assertEqual(len(rows), 200)
        losses = [r for r in rows if r["group"] == "loss56"]
        self.assertEqual(len(losses), 56)
        for name, n in [("late_loss", 55), ("shape_loss", 54), ("repeated", 56), ("supported_loss", 52)]:
            self.assertEqual(sum(r[name] for r in losses), n)
        for r in rows:
            self.assertAlmostEqual(r["mse_change"], r["late_mse"] + r["early_mse"])
            self.assertAlmostEqual(r["mse_change"], r["square_change"] + r["variance_change"])
        gap = [r for r in report.read("gap") if r["scheme"] == "double"]
        self.assertEqual(len(gap), 56)
        self.assertEqual(sum(r["group"] == "loss56" for r in gap), 12)
        self.assertAlmostEqual(
            fmean(r["abs_bias_delta_pp"] for r in gap) / fmean(abs(r["previous_bias"]) for r in gap),
            0.0109,
            places=4,
        )

    def test_denominators_and_width(self):
        bank = report.external_cells(report.read("external"))
        self.assertEqual(len(bank), 37 * 32)
        for (_, _, t, k), b in bank.items():
            self.assertEqual(set(b), set(design.METHODS))
            new, old = b["range"], b["robust"]
            self.assertEqual(new["hits"], b["width_only"]["hits"])
            self.assertEqual(old["hits"], b["point_only"]["hits"])
            for field in ("bias_pp", "rmse_pp"):
                self.assertAlmostEqual(new[field], b["point_only"][field])
                self.assertAlmostEqual(old[field], b["width_only"][field])
            for field in ("peak", "boards", "records", "trials", "stopped24", "stopped36", "stopped48"):
                self.assertEqual(new[field], old[field])
            self.assertLessEqual(new["peak"], 48)
            self.assertEqual(sum(new[f"stopped{j}"] for j in (24, 36, 48)), 100000)
            if k == "all":
                self.assertEqual(new["trials"], 100000)
            else:
                self.assertAlmostEqual(new["width_pp"], old["width_pp"] - 2 * rule.TRIM.get((t, k), 0.0))
                self.assertEqual(new["trials"], new[f"stopped{k}"] if (t, k) in rule.COMMON else 6000)

    def test_coverage_bounds(self):
        for view, m, n in [
            ("stops", "pool", 2664),
            ("external_stops", "range", 888),
            ("refit_stops", "range_refit", 192),
            ("double_stops", "range_double", 168),
        ]:
            rows = [
                r
                for r in report.read(view)
                if r["method"] == m and r["sample"] == "pooled" and r["stop"] == "combined"
            ]
            self.assertEqual(len(rows), 1)
            r = rows[0]
            self.assertEqual((r["cells"], r["invalid"], r["observed95"]), (n, 0, n))
        raw = [
            r
            for r in report.read("external")
            if r["method"] == "range" and r["sample"] == "pooled" and r["stop"] != "all"
        ]
        check = min(lower(r["hits"], r["trials"], 3552) for r in raw)
        stored = cli("--view", "external_stops", "--method", "range", "--stop", "combined")[0]
        self.assertAlmostEqual(check, stored["global_low_pct"])

    def test_paired_counts_and_identity(self):
        rows = report.read("pairs")
        self.assertEqual(len(rows), 2368 + 1920)
        for r in rows:
            self.assertTrue(all(isfinite(v) for v in r.values() if isinstance(v, float)))
            self.assertAlmostEqual(
                -r["mse"], r["increment_variance"] + r["twice_covariance"] + r["square_change"]
            )
            self.assertAlmostEqual(-r["mse"], r["rmse_pp"] ** 2 - r["previous_rmse"] ** 2)
        self.assertEqual(len(report.read("transitions")), 200)
        self.assertEqual(len(report.read("movements")), 480 * 4)

    def test_stability(self):
        rows = report.read("movements")
        for m in design.FOLD_METHODS:
            subset = [
                r
                for r in rows
                if r["method"] == m
                and r["scheme"] == "double"
                and r["stop"] == "all"
                and r["change"] in DOUBLE_NAMES
            ]
            self.assertEqual(len(subset), 56)
            self.assertTrue(all(abs(r["shift_pp"]) <= r["rms_shift_pp"] + 1e-12 for r in subset))
            actual = cli("--view", "stability", "--scheme", "double", "--group", "ordinary", "--method", m)[0]
            self.assertAlmostEqual(actual["mean_rms_shift_pp"], fmean(r["rms_shift_pp"] for r in subset))

    def test_cli(self):
        self.assertEqual(len(cli("--group", "loss56")), len(design.METHODS))
        self.assertEqual(len(cli("--view", "gap", "--scheme", "double")), 56)
        self.assertEqual(
            len(cli("--view", "matched", "--phase", "replay", "--group", "ordinary", "--scheme", "double")), 4
        )
        row = cli(
            "--input",
            "examples/center48.json",
            "--scope",
            "external",
            "--total",
            "345",
            "--target-rmse",
            "0.5",
            "--stop",
            "24",
        )[0]
        self.assertEqual(row["method"], "range")
        self.assertFalse(row["requires_manufacturer"])
        self.assertLessEqual(row["union_boards"], 48)

    def test_balanced_replay(self):
        before = report.external_cells(report.read("external"))
        after = report.external_cells(report.read("external", follow))
        self.assertEqual(set(before), set(after))
        for key, group in after.items():
            t, k = key[-2:]
            b, old = group["balanced"], group["robust"]
            for field in ("peak", "boards", "records", "trials", "stopped24", "stopped36", "stopped48"):
                self.assertEqual(b[field], old[field])
            self.assertLessEqual(b["peak"], 48)
            self.assertEqual(b["invalid"], 0)
            self.assertEqual(b["hits"], group["range"]["hits"])
            self.assertEqual(b["width_pp"], group["range"]["width_pp"])
            if k == "all":
                self.assertEqual(b["trials"], 100000)
            else:
                self.assertGreaterEqual(lower(b["hits"], b["trials"], 3552), 95)
                if (t, k) not in rule.COMMON:
                    for field in ("hits", "bias_pp", "rmse_pp", "trials"):
                        self.assertAlmostEqual(b[field], before[key]["robust"][field])
        for group in ("ordinary", "loss56", "stops"):
            rows = {r["method"]: r for r in cli("--balanced", "--group", group)}
            for field in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_mean"):
                self.assertLess(rows["balanced"][field], rows["robust"][field])
        for scheme, count in (("refit", 192), ("double", 168)):
            rows = cli(
                "--balanced",
                "--view",
                scheme + "_stops",
                "--method",
                "balanced_" + scheme,
                "--stop",
                "combined",
            )
            self.assertEqual((len(rows), rows[0]["observed95"], rows[0]["invalid"]), (1, count, 0))

    def test_balanced_pairs(self):
        pairs = report.read("pairs", follow)
        self.assertEqual(len(pairs), 2368 + 2880)
        for row in pairs:
            self.assertAlmostEqual(-row["mse"], row["rmse_pp"] ** 2 - row["previous_rmse"] ** 2)
            self.assertAlmostEqual(
                -row["mse"], row["increment_variance"] + row["twice_covariance"] + row["square_change"]
            )
        for study in (design, follow):
            for table in (
                "pairs",
                "external",
                "excluded",
                "movements",
                "aggregate",
                "matched",
                "uncertainty",
            ):
                for r in report.read(table, study):
                    self.assertTrue(all(isfinite(v) for v in r.values() if isinstance(v, float)))
