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
import shrink48_external as rule
import shrink48_report as report
from shrink48_design import CELLS, COHORTS
from shrink48_report import read

try:
    import numpy as np

    import strata48_study as legacy
    from shrink48_batch import predictions
    from shrink48_draw import matched
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args):
    return subprocess.run(
        [sys.executable, "-BS", "src/shrink48.py", "--format", "json", *args],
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
                expected = base + rule.residual(rule.parameters()[t, k], p, m, joint, stable)
                self.assertAlmostEqual(b["shrink"][0][j], min(100, max(0, expected)))
            np.testing.assert_array_equal(b["shrink"][2], b["margin"][2])
            np.testing.assert_allclose(b["shrink"][1] - b["shrink"][0], rule.prior.parameters()[t, k][0])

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
                    row = rule.calculate(data, len(f), t, k)
                    results = predictions(f[ids[i : i + 1, :n]], x[i : i + 1, :k], len(f), t, k)
                    self.assertAlmostEqual(row["anchor_pct"], results["anchor"][0][0])
                    batch = results["shrink"]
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
        for name, counts in zip(COHORTS["probe"], ([1, 10, 0, 9], [10, 9, 0, 1]), strict=True):
            a, b = matched([(f, ids), (f[::-1], ids)], name)
            np.testing.assert_array_equal(a[1], b[1])
            missing = np.setdiff1d(ids, a[1])
            self.assertEqual(len(missing), 20)
            np.testing.assert_array_equal(np.bincount(missing // 30), counts)

    @unittest.skipIf(np is None, "NumPy required")
    def test_fold_boundary(self):
        from shrink48_pilot import subset

        for omit in range(8):
            keep, (first, second) = subset(list(range(32)), omit)
            self.assertEqual(len(first), 14)
            self.assertEqual([i + 16 for i in first], second)
            self.assertEqual(set(range(16)) - set(first), {2 * omit, 2 * omit + 1})
            self.assertEqual(np.flatnonzero(keep).tolist(), first)


class Replay(unittest.TestCase):
    def test_xmc_pairing(self):
        for f, n in report.SIZES.items():
            data = read(f)
            for s in report.SAMPLES:
                bank = report.by_cell(data, s)
                self.assertEqual(len(bank), n)
                for b in bank.values():
                    old, new = b["select"], b["shrink"]
                    for k in ("bias_pp", "rmse_pp", "trials"):
                        self.assertEqual(old[k], new[k])
                    self.assertAlmostEqual(new["width_pp"], old["width_pp"])
                    self.assertEqual(new["hits"], old["hits"])
        cost = read("cost")

        def invoice(m):
            return [{k: v for k, v in r.items() if k != "method"} for r in cost if r["method"] == m]

        self.assertEqual(len(invoice("select")), 288)
        self.assertEqual(invoice("select"), invoice("shrink"))
        self.assertLessEqual(max(r["peak"] for r in cost), 48)

    def test_historical_mse(self):
        rows = read("history")
        self.assertEqual({report.key(r) for r in rows}, report.groups()["focus9"])
        self.assertEqual(len(rows), 9)
        for r in rows:
            self.assertLess(r["bias_pp"], r["previous_bias"])
            self.assertLess(r["previous_bias"], 0)
            self.assertGreater(r["initial_slope"], 0)
            self.assertAlmostEqual(
                r["mse_change"], r["twice_covariance"] + r["increment_variance"] + r["square_change"]
            )

    def test_selector_reproduction(self):
        prior = report.previous.read("folds")
        folds = read("folds")
        self.assertEqual(len(folds), 192 * 5)
        lookup = {(report.key(r), r["method"]): r for r in folds}
        for r in prior:
            m = "select_refit" if r["method"] == "select" else r["method"]
            new = lookup[report.key(r), m]
            for k in ("trials", "bias_pp", "rmse_pp", "coverage_pct", "width_pp"):
                self.assertAlmostEqual(new[k], r[k], places=10)
        self.assertEqual(len(read("refits")), 96)

    def test_matched_measurements(self):
        rows = read("external") + read("excluded")
        for sample in report.SAMPLES:
            bank = report.external_cells(rows, sample)
            self.assertEqual(len(bank), 23 * 32)
            for (name, _, t, k), b in bank.items():
                ref = b["select"]
                methods = report.EXTERNAL
                if name in COHORTS["known"]:
                    methods += report.REFITS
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
        bank = report.external_cells(read("external") + read("excluded"))
        pairs = read("pairs")
        self.assertEqual(len(pairs), 552 * 4 + 192 * 5)
        self.assertEqual(len({(report.key(r), r["reference"], r["method"]) for r in pairs}), len(pairs))
        for r in pairs:
            a, b = [bank[report.key(r)][r[k]] for k in ("reference", "method")]
            self.assertEqual(r["trials"], a["trials"])
            for prefix, row in (("previous_", a), ("", b)):
                for name in ("bias", "rmse"):
                    self.assertAlmostEqual(
                        r[prefix + name + ("" if prefix else "_pp")], row[name + "_pp"], places=10
                    )
            self.assertAlmostEqual(
                -r["mse"], r["twice_covariance"] + r["increment_variance"] + r["square_change"]
            )

    def test_coverage(self):
        for name, m, n in [
            ("stops", "shrink", 888),
            ("external_stops", "shrink", 184),
            ("refit_stops", "shrink_refit", 64),
        ]:
            rows = [r for r in read(name) if r["method"] == m and r["stop"] in report.STOPS]
            self.assertEqual(len(rows), 9)
            for r in rows:
                self.assertEqual((r["cells"], r["observed95"], r["invalid"]), (n, n, 0))
                self.assertGreaterEqual(r["coverage_min"], 95)
                self.assertGreaterEqual(r["global_low_pct"], 95)

    def test_predeclared_metrics(self):
        rows = read("aggregate")
        for sample in report.SAMPLES:
            for cohort in ("combined", "probe", "previous", "established"):
                b = {
                    r["method"]: r
                    for r in rows
                    if r["cohort"] == cohort and r["group"] == "stops" and r["sample"] == sample
                }
                for f in ("abs_bias_pp", "rmse_pp"):
                    self.assertLess(b["shrink"][f], b["select"][f])
            r = next(
                r
                for r in rows
                if r["sample"] == sample and r["group"] == "focus9" and r["method"] == "shrink"
            )
            self.assertEqual((r["vs_select_wins"], r["vs_taper_wins"]), (9, 9))
        v = {r["method"]: r for r in rows if r["sample"] == "pooled" and r["group"] == "other33"}
        self.assertGreater(v["shrink"]["abs_bias_pp"], v["select"]["abs_bias_pp"])
        self.assertEqual(v["shrink"]["vs_taper_losses"], 4)
        for sample in ("pilot", *report.SAMPLES):
            b = {
                r["method"]: r
                for r in read("fold_summary")
                if r["sample"] == sample and r["change"] == "all" and r["group"] == "stops"
            }
            self.assertEqual(b["shrink_refit"]["cells"], 192)
            for f in ("abs_bias_pp", "rmse_pp"):
                for ref in ("select_refit", "margin"):
                    self.assertLess(b["shrink_refit"][f], b[ref][f])
        for group in ("stops", *report.STOPS):
            rows = {
                r["method"]: r for r in read("sensitivity") if r["group"] == group and r["change"] == "all"
            }
            self.assertLess(rows["shrink_refit"]["rms_change_pp"], rows["select_refit"]["rms_change_pp"])

    def test_reports(self):
        for view, filters, n in [
            ("aggregate", ["--method", "shrink", "--group", "focus9"], 1),
            ("sensitivity", ["--method", "shrink_refit", "--change", "all"], 1),
            ("fold_summary", ["--change", "all", "--sample", "pilot"], 5),
        ]:
            out = cli("--view", view, *filters)
            self.assertEqual(out.returncode, 0, out.stderr)
            self.assertEqual(len(json.loads(out.stdout)), n)

    def test_repeat(self):
        rows = read("repeat")
        self.assertEqual(len(rows), 26)
        self.assertEqual(len({r["seed"] for r in rows}), 13)
        self.assertTrue(all(r["trials"] == 18000 and r["coverage_pct"] >= 95 for r in rows))
        for m in ("select", "taper"):
            a = [r for r in rows if r["reference"] == m and r["group"] == "focus9"]
            self.assertEqual({report.key(r) for r in a}, report.groups()["focus9"])
            for r in a:
                self.assertLess(abs(r["bias_pp"]), abs(r["previous_bias"]))
                self.assertLess(r["rmse_pp"], r["previous_rmse"])
            self.assertEqual(sum(r["supported_gain"] for r in a), 8)
        self.assertEqual(sum(r["supported_loss"] for r in rows if r["reference"] == "taper"), 3)

    def test_influence(self):
        rows = {
            r["method"]: r
            for r in read("fold_summary")
            if r["sample"] == "pooled" and r["change"] == "middle20" and r["group"] == "without_one"
        }
        a, b = rows["select_refit"], rows["shrink_refit"]
        self.assertEqual(a["cells"], 168)
        self.assertGreater(b["abs_bias_pp"], a["abs_bias_pp"])
        self.assertLess(b["rmse_pp"], a["rmse_pp"])
