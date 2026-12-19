"""Check the new interval, fixed comparison groups, capped observations and paired replays."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


import joint48_method
import margin48_method as xmc
import pool48_external as rule
import pool48_report as report
from pool48_design import CELLS, COHORTS
from pool48_report import read

try:
    import numpy as np

    import strata48_study as legacy
    from pool48_batch import predictions
    from pool48_draw import matched
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args):
    return subprocess.run(
        [sys.executable, "-BS", "src/pool48.py", "--format", "json", *args],
        cwd=ROOT,
        capture_output=True,
        check=False,
        text=True,
    )


class Live(unittest.TestCase):
    def test_offline(self):
        params = [
            "--input",
            "examples/center48.json",
            "--total",
            "143",
            "--target-rmse",
            ".5",
            "--stop",
            "24",
        ]
        for args in (["--scope", "external"], ["--scope", "xmc", "--source", "XMC2016"]):
            proc = cli(*params, *args)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            row = json.loads(proc.stdout)[0]
            self.assertEqual(row["union_boards"], 24)
            self.assertAlmostEqual(
                row["verification_pct"] + row.get("interval_shift_pp", 0),
                (row["lower_pct"] + row["upper_pct"]) / 2,
            )
        for args in (
            [],
            ["--scope", "xmc"],
            ["--scope", "external", "--omit", "block_04"],
            ["--scope", "external", "--seed", "1"],
            ["--scope", "external", "--group", "loss7"],
        ):
            self.assertEqual(cli(*params, *args).returncode, 2)
        self.assertEqual(
            cli("--schedule", "--seed", "1", "--total", "96", "--target-rmse", ".3").returncode, 2
        )
        plan = cli("--schedule", "--seed", "1", "--total", "345", "--target-rmse", ".3")
        rows = json.loads(plan.stdout)
        self.assertEqual((len(rows), len({r["board"] for r in rows})), (48, 48))

    def test_three_slopes(self):
        self.assertEqual(set(rule.parameters()), set(CELLS))
        self.assertTrue(all(len(c) == 3 for c in rule.parameters().values()))
        self.assertAlmostEqual(rule.anchor(0.2, 36, 3.9, 3.8, 3.9, 3.9, 0.55, 0.2), 3.905)
        self.assertAlmostEqual(rule.anchor(0.3, 48, 3.7, 3.71, 3.7, 3.7, 0.27, 0.2), 3.72)
        self.assertAlmostEqual(rule.residual((1, 2, 3), 4, 3, 2, 1), 5)

    def test_xmc_and_cost(self):
        args = json.loads((ROOT / "examples/center48.json").read_text()), 143, 0.5, 24, "XMC2016"
        old = xmc.calculate(*args)
        out = cli(
            "--scope",
            "xmc",
            "--input",
            "examples/center48.json",
            "--total",
            "143",
            "--stop",
            "24",
            "--target-rmse",
            ".5",
            "--source",
            "XMC2016",
        )
        self.assertEqual(out.returncode, 0, out.stderr)
        new = json.loads(out.stdout)[0]
        for k in ("verification_pct", "records", "union_boards", "width_pp"):
            self.assertEqual(new[k], old[k])

    @unittest.skipIf(np is None, "NumPy required")
    def test_scalar_vector(self):
        rng = np.random.default_rng(39021)
        for t, k in CELLS:
            n = joint48_method.PREFIX[t]
            y = rng.uniform(0.01, 10, (20, n))
            z = rng.uniform(0.01, 10, (20, k))
            # Reach the requested stop before testing the selector.
            z[:, :24] = 0.5
            if k == 36:
                z[:, :24] = np.tile([0.0, 11 * t], 12)
                z[:, 24:] = 5.5 * t
            if k == 48:
                z[:, :36] = np.tile([0.0, 8.0], 18)
            from margin48_batch import inputs

            _, controls = inputs(y, z, 345, t, k)
            b = {**controls, **predictions(y, z, 345, t, k)}
            for j in range(len(y)):
                p, m, joint, stable = [b[v][0][j] for v in ("taper", "margin", "joint", "stable")]
                cols = rule.prior.features(y[j].tolist(), z[j].tolist(), t, k, p, joint, stable)
                base = rule.anchor(t, k, p, m, joint, stable, cols[5] + 0.3, cols[6] + 0.2)
                expected = (
                    base
                    + rule.adjustment(t, k, p, *cols[4:8], cols[9])
                    + rule.residual(rule.parameters()[t, k], p, m, joint, stable)
                )
                self.assertAlmostEqual(b["pool"][0][j], min(100, max(0, expected)))
            np.testing.assert_array_equal(b["pool"][2], b["margin"][2])
            np.testing.assert_allclose(b["pool"][1] - b["pool"][0], rule.prior.parameters()[t, k][0])

    @unittest.skipIf(np is None, "NumPy required")
    def test_live_reserved_and_tail(self):
        for panel in joint48_method.PANELS:
            w = "block_04"
            with np.load(legacy.boot.DATA / (panel.lower() + ".npz")) as raw:
                pairs = (
                    100.0
                    * raw["counts"][:, raw["windows"].tolist().index(w)]
                    / legacy.boot.metadata(panel)["bits"]
                )
            ids, cols = legacy.draw(panel, 2183, 5)
            f, x, _, stops = legacy.assignments(panel, w, ids, cols)
            for t, ns in stops.items():
                n = joint48_method.PREFIX[t]
                for i, stop in enumerate(ns):
                    k = int(stop)
                    data = {
                        "prefix": [
                            {
                                "pairs_pct": pairs[ids[i, j]].tolist(),
                                "mismatches": 0,
                                "triple": [int(v) + 1 for v in legacy.boot.TRIPLES[cols[i, j]]],
                            }
                            for j in range(n)
                        ],
                        "continuation_pct": x[i, n:k].tolist(),
                    }
                    row = rule.calculate(data, len(f), t, k, guard=True)
                    results = predictions(f[ids[i : i + 1, :n]], x[i : i + 1, :k], len(f), t, k, guard=True)
                    self.assertAlmostEqual(row["pool_pct"], results["pool"][0][0])
                    self.assertAlmostEqual(row["shrink_pct"], results["shrink"][0][0])
                    batch = results["guard"]
                    self.assertAlmostEqual(row["verification_pct"], batch[0][0], places=11)
                    self.assertAlmostEqual(row["conditional_center_pct"], batch[1][0])
                    self.assertAlmostEqual(row["width_pp"], 2 * batch[2][0])
                    self.assertFalse(row["requires_manufacturer"])
                    self.assertEqual(row["records"], 9 * n + 3 * max(0, k - n))
                    self.assertEqual(row["union_boards"], max(n, k))

    @unittest.skipIf(np is None, "NumPy required")
    def test_challenge(self):
        f = np.repeat([0.2, 2.0, 5.0, 7.0], 30)
        ids = np.arange(len(f))
        for name, counts in zip(COHORTS["test"], ([2, 2, 0, 16], [16, 2, 0, 2]), strict=True):
            a, b = matched([(f, ids), (f[::-1], ids)], name)
            np.testing.assert_array_equal(a[1], b[1])
            missing = np.setdiff1d(ids, a[1])
            self.assertEqual(len(missing), 20)
            np.testing.assert_array_equal(np.bincount(missing // 30), counts)

    @unittest.skipIf(np is None, "NumPy required")
    def test_fold_boundary(self):
        from pool48_pilot import subset

        for omit in range(8):
            keep, (first, second) = subset(list(range(32)), omit, False)
            self.assertEqual(len(first), 14)
            self.assertEqual([i + 16 for i in first], second)
            self.assertEqual(set(range(16)) - set(first), {2 * omit, 2 * omit + 1})
            self.assertEqual(np.flatnonzero(keep).tolist(), first)

            if omit == 5:
                with self.assertRaises(ValueError):
                    subset(list(range(32)), omit, True)
                continue
            keep, (a, b) = subset(list(range(32)), omit, True)
            self.assertEqual(a, [x for x in first if x // 2 != 5])
            self.assertEqual([x + 16 for x in a], b)
            self.assertEqual(len(a), 12)
            self.assertEqual(np.flatnonzero(keep).tolist(), a)

    @unittest.skipIf(np is None, "NumPy required")
    def test_control_folds(self):
        from pool48_batch import refits
        from shrink48_batch import refits as past

        self.assertEqual(len(refits()), 180)
        for (scheme, name, t, k), (old, shrink, new) in refits().items():
            self.assertEqual(len(new), 3)
            if scheme == "refit":
                for a, b in zip((old, shrink), past()[name, t, k], strict=True):
                    np.testing.assert_array_equal(a, b)
            else:
                self.assertNotEqual(name, "middle20")

    def test_history_and_phase_filters(self):
        for args, n in (
            (["--view", "history", "--group", "loss158"], 158),
            (["--view", "history", "--tight", "other33"], 33),
            (["--view", "diagnosis", "--reference", "shrink", "--outcome", "loss", "--group", "loss158"], 26),
            (["--view", "diagnosis", "--reference", "shrink", "--outcome", "gain", "--tight", "other33"], 27),
            (["--view", "aggregate", "--cohort", "combined", "--method", "guard"], 1),
            (["--view", "fold_summary", "--scheme", "double", "--change", "all"], 4),
            (["--view", "fold_summary", "--scheme", "double", "--phase", "first", "--change", "all"], 3),
        ):
            p = cli(*args)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertEqual(len(json.loads(p.stdout)), n)


class Replay(unittest.TestCase):
    def test_xmc_pairing(self):
        for f, n in report.SIZES.items():
            data = read(f)
            for s in report.SAMPLES:
                bank = report.by_cell(data, s)
                self.assertEqual(len(bank), n)
                for b in bank.values():
                    old, new = b["select"], b["pool"]
                    for k in ("bias_pp", "rmse_pp", "trials"):
                        self.assertEqual(old[k], new[k])
                    self.assertAlmostEqual(new["width_pp"], old["width_pp"])
                    self.assertEqual(new["hits"], old["hits"])
        cost = read("cost")

        def invoice(m):
            return [{k: v for k, v in r.items() if k != "method"} for r in cost if r["method"] == m]

        self.assertEqual(len(invoice("select")), 288)
        self.assertEqual(invoice("select"), invoice("shrink"))
        self.assertEqual(invoice("pool"), invoice("shrink"))
        self.assertLessEqual(max(r["peak"] for r in cost), 48)

    def test_historical_mse(self):
        rows = read("history")
        self.assertEqual(len(rows), 552)
        lost = [r for r in rows if r["group"] == "loss158"]
        self.assertEqual(len(lost), 158)
        self.assertEqual(
            [sum(r[x] for r in lost) for x in ("anchor_loss", "repeated", "supported_loss")], [157, 148, 114]
        )
        tight = [r for r in rows if r["tight"] == "other33"]
        self.assertEqual(len(tight), 33)
        self.assertEqual(sum(r["previous_bias"] > 0 for r in tight), 32)
        self.assertEqual(sum(r["variance_change"] < 0 for r in tight), 32)
        for r in rows:
            self.assertAlmostEqual(r["mse_change"], r["variance_change"] + r["square_change"])
            self.assertAlmostEqual(r["fitted_mse_change"], r["rmse_pp"] ** 2 - r["anchor_rmse"] ** 2)

    def test_matched_measurements(self):
        for prefix in ("", "guard_"):
            self.check_matching(prefix)

    def check_matching(self, prefix):
        rows = read(prefix + "external") + read(prefix + "excluded")
        for sample in report.SAMPLES:
            bank = report.external_cells(rows, sample)
            self.assertEqual(len(bank), 25 * 32)
            for (name, _, t, k), b in bank.items():
                ref = b["select"]
                methods = report.EXTERNAL + (("guard",) if prefix else ())
                if name in COHORTS["known"]:
                    methods += report.REFITS + (("guard_refit",) if prefix else ())
                    if name != "middle20":
                        methods += report.DOUBLE + (("guard_double",) if prefix else ())
                self.assertEqual(set(b), set(methods))
                for m, v in b.items():
                    for field in (
                        "trials",
                        "boards",
                        "records",
                        "peak",
                        "stopped24",
                        "stopped36",
                        "stopped48",
                    ):
                        self.assertEqual(ref[field], v[field])
                    self.assertEqual(v["hits"] + v["above"] + v["below"], v["trials"])
                    self.assertLessEqual(v["peak"], 48)
                    if m not in ("partial", "taper"):
                        self.assertEqual(ref["width_pp"], v["width_pp"])
                if k == "all":
                    self.assertEqual(sum(ref[f"stopped{s}"] for s in report.STOPS), ref["trials"])
                    self.assertEqual(ref["trials"], 100000 if sample == "pooled" else 50000)
                else:
                    n = joint48_method.PREFIX[t]
                    self.assertEqual(ref["boards"], max(k, n))
                    self.assertEqual(ref["records"], 9 * n + 3 * max(0, k - n))
                    if ref["kind"] == "conditional":
                        self.assertEqual(ref["trials"], 6000 if sample == "pooled" else 3000)

    def test_pairs(self):
        for prefix in ("", "guard_"):
            self.check_pairs(prefix)

    def check_pairs(self, prefix):
        bank = report.external_cells(read(prefix + "external") + read(prefix + "excluded"))
        pairs = read(prefix + "pairs")
        self.assertEqual(len(pairs), 600 * 4 + 360 * 2)
        self.assertEqual(len({(report.key(r), r["reference"], r["method"]) for r in pairs}), len(pairs))
        for r in pairs:
            a, b = [bank[report.key(r)][r[k]] for k in ("reference", "method")]
            self.assertEqual(r["trials"], a["trials"])
            for label, row in (("previous_", a), ("", b)):
                for name in ("bias", "rmse"):
                    self.assertAlmostEqual(
                        r[label + name + ("" if label else "_pp")], row[name + "_pp"], places=10
                    )
            self.assertAlmostEqual(
                -r["mse"], r["twice_covariance"] + r["increment_variance"] + r["square_change"]
            )

    def test_coverage(self):
        for name, m, n in [
            ("stops", "pool", 888),
            ("external_stops", "pool", 200),
            ("refit_stops", "pool_refit", 64),
            ("double_stops", "pool_double", 56),
            ("guard_external_stops", "guard", 200),
            ("guard_refit_stops", "guard_refit", 64),
            ("guard_double_stops", "guard_double", 56),
        ]:
            rows = [r for r in read(name) if r["method"] == m and r["stop"] in report.STOPS]
            self.assertEqual(len(rows), 9)
            for r in rows:
                self.assertEqual((r["cells"], r["observed95"], r["invalid"]), (n, n, 0))
                self.assertGreaterEqual(r["coverage_min"], 95)
                self.assertGreaterEqual(r["global_low_pct"], 95)

    def test_campaigns(self):
        first = read("external_proposals")
        later = read("guard_external_proposals")
        self.assertEqual(len(first), 500)
        self.assertEqual(len(later), 500)
        self.assertEqual(len({r["seed"] for r in first + later}), 1000)
        self.assertTrue(all(r["accepted"] == 3000 for r in first + later))
        self.assertEqual(len(report.groups()["other33"] & report.groups()["loss158"]), 8)
        rows = read("guard_aggregate")
        for sample in report.SAMPLES:
            for group, size in (("stops", 600), ("loss158", 158), ("other33", 33), ("ordinary", 200)):
                cohort = "combined" if group in ("stops", "ordinary") else "established"
                b = {
                    r["method"]: r
                    for r in rows
                    if r["sample"] == sample and r["cohort"] == cohort and r["group"] == group
                }
                old, new = b["shrink"], b["guard"]
                self.assertEqual(new["cells"], size)
                self.assertLess(new["rmse_pp"], old["rmse_pp"])
                self.assertEqual(new["abs_bias_pp"] < old["abs_bias_pp"], group != "ordinary")
                self.assertEqual(new["width_pp"], old["width_pp"])

    def test_double_exclusion(self):
        summary = read("guard_fold_summary")
        sensitivity = read("guard_sensitivity")
        for sample in report.SAMPLES:
            rows = [r for r in summary if r["sample"] == sample]
            paired = {r["method"]: r for r in rows if r["group"] == "stops" and r["change"] == "all"}
            for field in ("abs_bias_pp", "rmse_pp"):
                self.assertLess(paired["guard_double"][field], paired["shrink_double"][field])
            for m in (*report.XMC, "guard"):
                only = next(
                    r
                    for r in rows
                    if r["group"] == "without_one"
                    and r["change"] == "middle20"
                    and r["method"] == m + "_refit"
                )
                both = paired[m + "_double"]
                delta = next(
                    r
                    for r in sensitivity
                    if r["sample"] == sample
                    and r["group"] == "stops"
                    and r["change"] == "all"
                    and r["method"] == m
                )
                self.assertEqual((only["cells"], both["cells"], delta["cells"]), (168, 168, 168))
                for field in ("abs_bias", "rmse"):
                    self.assertAlmostEqual(
                        both[field + "_pp"] - only[field + "_pp"], delta[field + "_delta_pp"]
                    )

    def test_independent_rare_check(self):
        rows = read("repeat")
        self.assertEqual(len(rows), 84)
        self.assertEqual(len({r["seed"] for r in rows}), 42)
        self.assertTrue(all(r["trials"] == 18000 and r["coverage_pct"] >= 95 for r in rows))
        for g in ("focus9", "other33"):
            for ref in ("shrink", "select"):
                subset = [r for r in rows if r["group"] == g and r["reference"] == ref]
                self.assertEqual({report.key(r) for r in subset}, report.groups()[g])
