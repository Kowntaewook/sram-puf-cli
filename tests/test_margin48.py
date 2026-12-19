"""Check the new interval, fixed comparison groups, capped observations and paired replays."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import joint48_method
import margin48_external as rule
import margin48_method as xmc
import margin48_report as report
import taper48_method
from margin48_groups import RISK
from margin48_report import read

try:
    import numpy as np

    import strata48_study as legacy
    from margin48_batch import predictions
    from margin48_draw import matched
    from taper48_pairs import paired
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args):
    return subprocess.run(
        [sys.executable, "-BS", "src/margin48.py", "--format", "json", *args],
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
            cli("--schedule", "--seed", "1", "--total", "47", "--target-rmse", ".3").returncode, 2
        )
        plan = cli("--schedule", "--seed", "1", "--total", "345", "--target-rmse", ".3")
        rows = json.loads(plan.stdout)
        self.assertEqual((len(rows), len({r["board"] for r in rows})), (48, 48))

    def test_xmc_only_width(self):
        raw = json.loads((ROOT / "examples/center48.json").read_text())
        args = raw, 143, 0.5, 24, "XMC2016"
        old = taper48_method.calculate(*args)
        new = xmc.calculate(*args)
        for field in ("verification_pct", "adjustment_pp", "increment_pp", "records", "union_boards"):
            self.assertEqual(new[field], old[field])
        self.assertAlmostEqual(new["width_pp"], 0.975 * old["width_pp"])

    def test_calibration_and_observation_contract(self):
        self.assertEqual(set(rule.parameters()), set(rule.CELLS))
        for (t, k), (offset, h, sym, w) in rule.parameters().items():
            self.assertEqual(len(w), 40)
            self.assertTrue(0 < offset < h <= sym < 1)
            n = joint48_method.PREFIX[t]
            with self.assertRaises(ValueError):
                rule.features([1.0] * n, [1.0] * (k + 1), t, k, 1.0, 1.0, 1.0)

    @unittest.skipIf(np is None, "NumPy required")
    def test_all_batch_cells(self):
        rng = np.random.default_rng(3701)
        for t, k in rule.CELLS:
            n = joint48_method.PREFIX[t]
            y = rng.uniform(0, 12, (5, n))
            z = rng.uniform(0, 12, (5, k))
            z[:, :24] = np.tile([0, 5], 12) if k > 24 else 0.5
            if k == 36:
                z[:, :24] = np.tile([0, 11 * t], 12)
                z[:, 24:] = 5.5 * t
            if k == 48:
                z[:, :36] = np.tile([0, 8], 18)
            values = predictions(y, z, 325, t, k)
            a, h, _, w = rule.parameters()[t, k]
            for i in range(len(y)):
                base, joint, stable = [values[m][0][i] for m in ("taper", "joint", "stable")]
                terms = rule.features(y[i].tolist(), z[i].tolist(), t, k, base, joint, stable)
                point = min(100, max(0, base + sum(c * val for c, val in zip(w, terms, strict=True))))
                result, mid, radius = values["margin"]
                self.assertAlmostEqual(point, result[i], places=11)
                self.assertAlmostEqual(mid[i], point + a, places=11)
                self.assertEqual(radius[i], h)

    @unittest.skipIf(np is None, "NumPy required")
    def test_accelerator(self):
        import shutil

        if not shutil.which("c++"):
            self.skipTest("No compiler")
        from margin48_inverse import invert

        rng = np.random.default_rng(381)
        per = np.sort(rng.random((8, 25, 72)), axis=2)
        per[:, :, -1] = 1
        a = rng.integers(8, size=600)
        ix = rng.integers(25, size=(len(a), 24))
        u = rng.random(ix.shape)
        left = invert(a, ix, per, u)
        expected = (per[a[:, None], ix] <= u[:, :, None]).sum(2)

        def keep(rows):
            return (np.diff(np.sort(rows, axis=1), axis=1) > 0).all(1)

        np.testing.assert_array_equal(keep(left), keep(expected))
        self.assertTrue(keep(expected).any())
        np.testing.assert_array_equal(left[keep(left)], expected[keep(expected)])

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
                    batch = predictions(f[ids[i : i + 1, :n]], x[i : i + 1, :k], len(f), t, k)["margin"]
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
        for name, counts in zip(rule.COHORTS["extra"], ([3, 14, 0, 3], [9, 2, 0, 9]), strict=True):
            a, b = matched([(f, ids), (f[::-1], ids)], name)
            np.testing.assert_array_equal(a[1], b[1])
            missing = np.setdiff1d(ids, a[1])
            self.assertEqual(len(missing), 20)
            np.testing.assert_array_equal(np.bincount(missing // 30), counts)

    @unittest.skipIf(np is None, "NumPy required")
    def test_pair_signs(self):
        for old, new in ((3.0, -1.0), (-3.0, 1.0), (-2.0, -1.0), (2.0, 1.0)):
            self.assertEqual(paired(np.tile([old, new], (10, 1)), 31)["supported_gain"], 1)
            self.assertEqual(paired(np.tile([new, old], (10, 1)), 31)["supported_loss"], 1)
        v = paired(np.tile([1.0, -1.0], (10, 1)), 31)
        self.assertEqual(v["supported_gain"] + v["supported_loss"], 0)


class Results(unittest.TestCase):
    def test_frozen_disjoint_sets(self):
        history = read("history")
        cells = set()
        for g, n in [("loss47", 47), ("loss8", 8)]:
            rows = [r for r in history if r["sample"] == "pooled" and r["group"] == g]
            self.assertEqual(len(rows), n)
            for r in rows:
                cells.add((r["change"], r["panel"], r["target"], r["stop"]))
                self.assertLess(max(r["abs_gain_pp"], r["rmse_gain_pp"]), 0)
                self.assertAlmostEqual(r["mse_change"], r["variance_change"] + r["bias_square_change"])
        self.assertEqual(len(cells), 55)

    def test_xmc_pairing(self):
        for f, n in report.SIZES.items():
            data = read(f)
            for s in report.SAMPLES:
                bank = report.by_cell(data, s)
                self.assertEqual(len(bank), n)
                for b in bank.values():
                    old, new = b["taper"], b["margin"]
                    for k in ("bias_pp", "rmse_pp", "trials"):
                        self.assertEqual(old[k], new[k])
                    self.assertAlmostEqual(new["width_pp"], 0.975 * old["width_pp"])
                    self.assertLessEqual(new["hits"], old["hits"])
        cost = read("cost")

        def invoice(m):
            return [{k: v for k, v in r.items() if k != "method"} for r in cost if r["method"] == m]

        self.assertEqual(len(invoice("joint")), 288)
        self.assertEqual(invoice("taper"), invoice("margin"))
        self.assertLessEqual(max(r["peak"] for r in cost), 48)

    def test_exact_coverage(self):
        for f, n in [("stops", 888), ("external_stops", 152)]:
            rows = [
                r
                for r in read(f)
                if r["method"] == "margin" and r["sample"] == "pooled" and r["stop"] in report.STOPS
            ]
            self.assertEqual(len(rows), 3)
            for r in rows:
                self.assertEqual((r["cells"], r["observed95"], r["invalid"]), (n, n, 0))
                self.assertGreaterEqual(r["coverage_min"], 95)
                self.assertGreaterEqual(r["global_low_pct"], 95)

    def test_matched_external(self):
        rows = read("external")
        for sample in report.SAMPLES:
            bank = report.history.prior.external_cells(rows, sample)
            self.assertEqual(len(bank), 19 * 32)
            for (name, panel, t, k), b in bank.items():
                wide, new = b["taper"], b["margin"]
                for m in report.EXTERNAL:
                    r = b[m]
                    self.assertLessEqual(r["peak"], 48)
                    for key in ("trials", "boards", "records", "peak", "stopped24", "stopped36", "stopped48"):
                        self.assertEqual(r[key], wide[key])
                    self.assertEqual(r["hits"] + r["above"] + r["below"], r["trials"])
                self.assertLessEqual(new["width_pp"], wide["width_pp"] + 1e-10)
                for method, control in [
                    ("width_only", "taper"),
                    ("point_only", "margin"),
                    ("centered", "margin"),
                ]:
                    for col in ("bias_pp", "rmse_pp"):
                        self.assertEqual(b[method][col], b[control][col])
                if k == "all":
                    self.assertEqual(new["trials"], 100000 if sample == "pooled" else 50000)
                    self.assertEqual(new["trials"], sum(new[f"stopped{i}"] for i in report.STOPS))
                    continue
                ref = b["joint" if (t, k) in RISK else "taper"]
                self.assertEqual(b["rollback"]["bias_pp"], ref["bias_pp"])
                self.assertAlmostEqual(new["width_pp"], 2 * rule.parameters()[t, k][1])
                self.assertGreaterEqual(new["coverage_pct"], 95)
                n = joint48_method.PREFIX[t]
                self.assertEqual(new["boards"], max(n, k))
                self.assertEqual(new["records"], 9 * n + 3 * max(0, k - n))
                if new["kind"] == "conditional":
                    self.assertEqual(new["trials"], 6000 if sample == "pooled" else 3000)

    def test_comparison_and_controls(self):
        rows = read("aggregate")
        for group in (
            "loss47",
            "loss8",
            "loss13",
            "loss7",
            "loss11",
            "prior143",
            "previous",
            "combined",
            "extra",
        ):
            for sample in report.SAMPLES:
                b = {
                    r["method"]: r
                    for r in rows
                    if r["sample"] == sample
                    and (r["group"] == group or (r["cohort"] == group and r["group"] == "stops"))
                }
                for col in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_mean"):
                    self.assertLess(b["margin"][col], b["taper"][col], (group, sample, col))
                if group in report.REFERENCES and sample == "pooled":
                    col = f"vs_{report.REFERENCES[group]}_losses"
                    self.assertLess(b["margin"][col], b["taper"][col])
        s = {
            r["method"]: r
            for r in read("sensitivity")
            if r["group"] == "combined" and r["sample"] == "pooled"
        }
        self.assertEqual(s["defer"]["vs_taper_losses"], 16)
        self.assertEqual(s["margin"]["vs_taper_losses"], 35)
        self.assertGreater(s["defer"]["abs_bias_pp"], s["margin"]["abs_bias_pp"])

    def test_paired_reproduction(self):
        def key(r):
            return tuple(r[k] for k in ("change", "panel", "target", "stop", "reference", "method"))

        for file, n, name in [
            ("pairs", 110, "diagnosis"),
            ("all_pairs", 456, "diagnosis"),
            ("history_pairs", 55, "history"),
        ]:
            rows = read(file)
            self.assertEqual(len(set(map(key, rows))), n)
            self.assertEqual(len(rows), n)
            match = {key(r): r for r in read(name) if r["sample"] == "pooled"}
            for r in rows:
                other = match[key(r)]
                for col in ("trials", "previous_bias", "previous_rmse", "bias_pp", "rmse_pp"):
                    self.assertAlmostEqual(r[col], other[col], places=11)
                self.assertAlmostEqual(
                    r["increment_variance"] + r["twice_covariance"], other["variance_change"]
                )
                self.assertAlmostEqual(-r["mse"], other["mse_change"])

    def test_reports(self):
        for group, n in [("loss47", 47), ("loss8", 8)]:
            out = cli("--view", "aggregate", "--group", group, "--method", "margin")
            self.assertEqual(out.returncode, 0, out.stderr)
            self.assertEqual(json.loads(out.stdout)[0]["cells"], n)
        self.assertEqual(cli("--view", "summary", "--group", "loss7").returncode, 2)
