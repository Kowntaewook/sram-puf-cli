"""Regression checks for both stages of the composition study."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import center48
import joint48_method
import robust48_design as initial
import robust48_external as rule
import robust48_follow as follow
import robust48_report as report

try:
    import numpy as np

    import robust48_augmented as augmented
    from robust48_batch import predictions
    from robust48_pilot import FOLDS, included
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args):
    p = subprocess.run(
        [sys.executable, "-BS", "src/robust48.py", "--format", "json", *args],
        cwd=ROOT,
        text=True,
        check=True,
        capture_output=True,
    )
    return json.loads(p.stdout)


class Controls(unittest.TestCase):
    @unittest.skipIf(np is None, "Numerical replay dependencies")
    def test_live_vector_agreement(self):
        rng = np.random.default_rng(22008100)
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
                for second in (False, True):
                    row = rule.calculate(data, 345, t, k, followup=second)
                    bank = predictions(y.mean(1)[None, :], z[None, :], 345, t, k, followup=second)
                    for field, m in (
                        ("verification_pct", "robust"),
                        ("natural_pct", "natural"),
                        ("damped_pct", "damped"),
                    ):
                        self.assertAlmostEqual(row[field], bank[m][0][0], places=11)
                    self.assertAlmostEqual(row["conditional_center_pct"], bank["robust"][1][0])
                    self.assertEqual(row["records"], 9 * n + 3 * max(0, k - n))
                    self.assertEqual(row["union_boards"], max(n, k))
                    self.assertAlmostEqual(row["width_pp"], 2 * bank["guard"][2][0])
                    if second:
                        first = rule.calculate(data, 345, t, k, followup=False)
                        self.assertAlmostEqual(first["verification_pct"], bank["first"][0][0])

    @unittest.skipIf(np is None, "Numerical replay dependencies")
    def test_masks_and_folds(self):
        f = np.repeat([0.25, 2.0, 4.0, 7.0, 10.0], 60)
        ids = np.arange(len(f))
        masks = list(augmented.masks(f))
        self.assertEqual(len({k.tobytes() for _, _, k in masks}), 50)
        for name, counts in follow.ADDED.items():
            a, b = follow.matched([(f, ids), (f[::-1], ids)], name)
            np.testing.assert_array_equal(a[1], b[1])
            l, m, u, c = counts
            np.testing.assert_array_equal(np.bincount(np.setdiff1d(ids, a[1]) // 60), [l, m, c, u])
        for s, omit in FOLDS:
            expected = {omit} if s != "full" else set()
            if s == "double":
                expected.add("middle20")
            self.assertEqual({c for c in initial.ESTABLISHED if not included(c, s, omit)}, expected)
        for study in (initial, follow):
            self.assertEqual(set(rule.parameters(study is follow)), set(FOLDS))
            for r in report.read("parameters", study):
                expected = 400 if study is follow else {"full": 200, "refit": 192, "double": 184}[r["scheme"]]
                self.assertEqual(r["ordinary"], expected)

    def test_history(self):
        block = report.read("history", initial)
        losses = [r for r in block if r["group"] == "loss48"]
        self.assertEqual(len(losses), 48)
        self.assertTrue(
            all(0 < r["previous_bias"] < r["bias_pp"] and r["late_loss"] and r["repeated"] for r in losses)
        )
        self.assertEqual(sum(r["early_loss"] for r in losses), 3)
        for r in block:
            self.assertAlmostEqual(
                r["abs_bias_delta_pp"], r["late_contribution_pp"] + r["early_contribution_pp"]
            )
            self.assertAlmostEqual(r["mse_change"], r["variance_change"] + r["square_change"])
        early = [r for r in block if r["stop"] == 24]
        self.assertEqual(len(early), 200)
        ratio = sum(r["abs_bias_delta_pp"] for r in early if r["target"] == 0.5) / sum(
            r["abs_bias_delta_pp"] for r in early
        )
        self.assertAlmostEqual(ratio, 0.886, places=3)

    def test_offline(self):
        self.assertEqual(len(cli("--initial")), 6)
        self.assertEqual(len(cli("--view", "history", "--initial", "--group", "loss48")), 48)
        data = cli(
            "--input",
            "examples/center48.json",
            "--scope",
            "external",
            "--total",
            "345",
            "--stop",
            "24",
            "--target-rmse",
            ".5",
        )
        self.assertEqual(data[0]["calibration"], "augmented")
        plan = cli("--schedule", "--total", "345", "--target-rmse", ".3", "--seed", "4")
        self.assertEqual(len({r["board"] for r in plan}), 48)


class Recorded(unittest.TestCase):
    def test_width_cap_and_replay(self):
        for study in (initial, follow):
            rows = report.read("external", study) + report.read("excluded", study)
            for sample in report.SAMPLES:
                bank = report.external_cells(rows, sample)
                self.assertEqual(len(bank), 32 * len(study.CHANGES))
                for (name, _, t, k), b in bank.items():
                    ref = b["natural"]
                    n = joint48_method.PREFIX[t]
                    self.assertEqual(
                        set(b),
                        set(study.METHODS)
                        | {m + "_" + s for s in study.schemes(name) for m in study.FOLD_METHODS},
                    )
                    for r in b.values():
                        for field in (
                            "trials",
                            "width_pp",
                            "peak",
                            "records",
                            "boards",
                            "stopped24",
                            "stopped36",
                            "stopped48",
                        ):
                            self.assertEqual(r[field], ref[field])
                        self.assertEqual(r["trials"], r["hits"] + r["above"] + r["below"])
                        self.assertLessEqual(r["peak"], 48)
                        self.assertAlmostEqual(r["records"], 9 * n + 3 * (r["boards"] - n))
                    if k == "all":
                        self.assertEqual(sum(ref["stopped" + str(j)] for j in (24, 36, 48)), ref["trials"])
                        self.assertEqual(ref["trials"], 100000 if sample == "pooled" else 50000)
                    else:
                        self.assertEqual(ref["boards"], max(n, k))

    def test_movements_and_pairs(self):
        for study in (initial, follow):
            bank = report.external_cells(report.read("external", study) + report.read("excluded", study))
            pairs = report.read("pairs", study)
            self.assertEqual(len(pairs), 64 * len(study.CHANGES) + 960 * (len(study.FOLD_METHODS) - 2))
            for r in pairs:
                data = bank[report.key(r)]
                for m, k in [(r["reference"], "previous_bias"), (r["method"], "bias_pp")]:
                    self.assertAlmostEqual(r[k], data[m]["bias_pp"])
                    self.assertEqual(r["trials"], data[m]["trials"])
                self.assertAlmostEqual(
                    -r["mse"], r["square_change"] + r["increment_variance"] + r["twice_covariance"]
                )
            for r in report.read("movements", study):
                b = bank[report.key(r)]
                m = r["method"]
                slope = b[m + "_" + r["scheme"]]
                base = b["robust" if m == "nested" else m]
                self.assertEqual(r["trials"], slope["trials"])
                self.assertAlmostEqual(r["shift_pp"], slope["bias_pp"] - base["bias_pp"])
                self.assertLessEqual(abs(r["shift_pp"]), r["rms_shift_pp"] + 1e-12)

    def test_coverage(self):
        from residual48_study import lower

        for study in (initial, follow):
            family = 2664 + 24 * len(study.CHANGES)
            cells = report.read("external", study)
            for s in report.SAMPLES:
                raw = [
                    r for r in cells if r["sample"] == s and r["method"] == "robust" and r["stop"] != "all"
                ]
                self.assertEqual(len(raw), family - 2664)
                stored = next(
                    r
                    for r in report.read("external_stops", study)
                    if r["sample"] == s and r["stop"] == "combined" and r["method"] == "robust"
                )
                self.assertAlmostEqual(
                    stored["global_low_pct"], min(lower(r["hits"], r["trials"], family) for r in raw)
                )
            for f in ("stops", "external_stops", "double_stops", "refit_stops"):
                for r in report.read(f, study):
                    if r["method"].split("_")[0] in ("pool", "robust", "nested"):
                        self.assertEqual(r["invalid"], 0)
                        self.assertGreaterEqual(r["coverage_min"], 95.0)
                        if r["sample"] == "pooled":
                            self.assertGreaterEqual(r["global_low_pct"], 95.0)

    def test_followup_targets(self):
        for sample in report.SAMPLES:
            for view, method, reference, groups in [
                ("aggregate", "robust", "natural", ("ordinary", "loss48", 24, 36, 48, "stops")),
                ("fold_summary", "nested_double", "natural_double", ("ordinary",)),
            ]:
                rows = report.read(view)
                for g in groups:
                    scores = {
                        r["method"]: r
                        for r in rows
                        if r["sample"] == sample
                        and r["change"] == "all"
                        and r.get("cohort", "established") == "established"
                        and r["group"] == g
                    }
                    for field in ("abs_bias_pp", "rmse_pp"):
                        self.assertLess(scores[method][field], scores[reference][field])
        shifts = {
            r["method"]: r
            for r in report.read("stability")
            if r["scheme"] == "double" and r["group"] == "ordinary"
        }
        self.assertLess(shifts["nested"]["mean_rms_shift_pp"], shifts["natural"]["mean_rms_shift_pp"])

    def test_separate_recheck(self):
        rows = cli("--view", "recheck", "--method", "robust")
        self.assertEqual(len(rows), 2)
        for r in rows:
            self.assertEqual(r["trials"], 20000)
            self.assertGreaterEqual(r["global_low_pct"], 95)
        external = report.read("external")
        trials = [
            r["trials"]
            for r in external
            if r["method"] == "robust"
            and r["change"] == "thin_low"
            and r["stop"] == 24
            and r["target"] == 0.3
            and r["panel"] == "AuthentiMem_02_10"
        ]
        self.assertEqual(sorted(trials), [3000, 3000, 6000])

    def test_fixed_endpoints(self):
        rows = report.read("aggregate")
        for g in ("ordinary", "loss48", "other152", "stops", 24, 36, 48):
            scores = {
                r["method"]: r
                for r in rows
                if r["sample"] == "pooled" and r["group"] == g and r["cohort"] == "established"
            }
            self.assertEqual(set(scores), set(follow.METHODS))
            self.assertEqual(
                scores["robust"]["cells"], {"loss48": 48, "other152": 152, "stops": 600}.get(g, 200)
            )
        self.assertEqual(len(cli("--group", "loss48")), 7)
        self.assertEqual(
            len(
                cli(
                    "--view",
                    "matched",
                    "--cohort",
                    "matched",
                    "--scheme",
                    "double",
                    "--phase",
                    "replay",
                    "--group",
                    "ordinary",
                )
            ),
            5,
        )
        self.assertEqual(len(report.read("transitions")), 200)
