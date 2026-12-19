"""Check the new interval, fixed comparison groups, capped observations and paired replays."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import joint48_method
import taper48_external as rule
import taper48_method as xmc
import taper48_report as report
from taper48_report import read

try:
    import numpy as np

    import strata48_study as legacy
    from taper48_batch import extra
    from taper48_mixture import matched
    from taper48_pairs import paired
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args):
    return subprocess.run(
        [sys.executable, "-BS", "src/taper48.py", "--format", "json", *args],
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
            self.assertAlmostEqual(row["verification_pct"], (row["lower_pct"] + row["upper_pct"]) / 2)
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
        old = joint48_method.calculate(*args, scaled=True)
        new = xmc.calculate(*args)
        for field in ("verification_pct", "adjustment_pp", "increment_pp", "records", "union_boards"):
            self.assertEqual(new[field], old[field])
        self.assertAlmostEqual(new["width_pp"], 0.94 * old["width_pp"])

    def test_calibration_and_observation_contract(self):
        self.assertEqual(set(rule.parameters()), set(rule.CELLS))
        for (t, k), (h, w) in rule.parameters().items():
            self.assertEqual(len(w), 90)
            self.assertTrue(0 < h < 1)
            n = rule.previous.PREFIX[t]
            with self.assertRaises(ValueError):
                rule.correction([1.0] * n, [1.0] * (k + 1), 1.0, 1.0, t, k)

    @unittest.skipIf(np is None, "NumPy required")
    def test_all_batch_cells(self):
        rng = np.random.default_rng(3701)
        for t, k in rule.CELLS:
            n = rule.previous.PREFIX[t]
            y = rng.uniform(0, 12, (5, n))
            z = rng.uniform(0, 12, (5, k))
            z[:, :24] = np.tile([0, 5], 12) if k > 24 else 0.5
            if k == 36:
                z[:, :24] = np.tile([0, 11 * t], 12)
                z[:, 24:] = 5.5 * t
            if k == 48:
                z[:, :36] = np.tile([0, 8], 18)
            values = {m: (a, h) for m, a, _, h in extra(y, z, 325, t, k)}
            for i in range(len(y)):
                point, h = rule.correction(
                    y[i].tolist(), z[i].tolist(), values["joint"][0][i], values["stable"][0][i], t, k
                )
                self.assertAlmostEqual(point, values["taper"][0][i], places=11)
                self.assertEqual(h, values["taper"][1][i])

    @unittest.skipIf(np is None, "NumPy required")
    def test_live_reserved_and_tail(self):
        for panel in xmc.joint.PANELS:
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
                n = xmc.joint.PREFIX[t]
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
                    batch = list(extra(f[ids[i : i + 1, :n]], x[i : i + 1, :k], len(f), t, k))[-1]
                    self.assertAlmostEqual(row["verification_pct"], batch[1][0], places=11)
                    self.assertAlmostEqual(row["width_pp"], 2 * batch[3][0])
                    self.assertFalse(row["requires_manufacturer"])
                    self.assertEqual(row["records"], 9 * n + 3 * max(0, k - n))
                    self.assertEqual(row["union_boards"], max(n, k))

    @unittest.skipIf(np is None, "NumPy required")
    def test_challenge(self):
        f = np.repeat([0.2, 2.0, 5.0, 7.0], 30)
        ids = np.arange(len(f))
        for name, counts in zip(rule.COHORTS["challenge"], ([12, 6, 0, 2], [2, 6, 0, 12]), strict=True):
            a, b = matched([(f, ids), (f[::-1], ids)], np.zeros(len(f), int), name)
            np.testing.assert_array_equal(a[0][1], b[0][1])
            missing = np.setdiff1d(ids, a[0][1])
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
        for g, n in [("loss13", 13), ("loss7", 7), ("loss11", 11)]:
            rows = [r for r in history if r["sample"] == "pooled" and r["group"] == g]
            self.assertEqual(len(rows), n)
            for r in rows:
                cells.add((r["change"], r["panel"], r["target"], r["stop"]))
                self.assertLess(max(r["abs_gain_pp"], r["rmse_gain_pp"]), 0)
                self.assertAlmostEqual(r["mse_change"], r["variance_change"] + r["bias_square_change"])
        self.assertEqual(len(cells), 31)

    def test_xmc_pairing(self):
        for f, n in report.SIZES.items():
            data = read(f)
            for s in report.SAMPLES:
                bank = report.by_cell(data, s)
                self.assertEqual(len(bank), n)
                for b in bank.values():
                    old, new = b["joint"], b["taper"]
                    for k in ("bias_pp", "rmse_pp", "trials"):
                        self.assertEqual(old[k], new[k])
                    self.assertAlmostEqual(new["width_pp"], 0.94 * old["width_pp"])
                    self.assertLessEqual(new["hits"], old["hits"])
        cost = read("cost")

        def invoice(m):
            return [{k: v for k, v in r.items() if k != "method"} for r in cost if r["method"] == m]

        self.assertEqual(len(invoice("joint")), 288)
        self.assertEqual(invoice("joint"), invoice("taper"))
        self.assertLessEqual(max(r["peak"] for r in cost), 48)

    def test_exact_coverage(self):
        for f, n in [("stops", 888), ("external_stops", 136)]:
            rows = [
                r
                for r in read(f)
                if r["method"] == "taper" and r["sample"] == "pooled" and r["stop"] in report.STOPS
            ]
            self.assertEqual(len(rows), 3)
            for r in rows:
                self.assertEqual((r["cells"], r["observed95"], r["invalid"]), (n, n, 0))
                self.assertGreaterEqual(r["coverage_min"], 95)

    def test_matched_external(self):
        rows = read("external")
        for sample in report.SAMPLES:
            bank = report.history.prior.external_cells(rows, sample)
            self.assertEqual(len(bank), 17 * 32)
            for (name, panel, t, k), b in bank.items():
                wide, new = b["joint"], b["taper"]
                for m in report.EXTERNAL:
                    r = b[m]
                    self.assertLessEqual(r["peak"], 48)
                    for key in ("trials", "boards", "records", "peak", "stopped24", "stopped36", "stopped48"):
                        self.assertEqual(r[key], wide[key])
                    self.assertEqual(r["hits"] + r["above"] + r["below"], r["trials"])
                self.assertLess(new["width_pp"], wide["width_pp"])
                for method, control in [("width_only", "joint"), ("point_only", "taper")]:
                    for col in ("bias_pp", "rmse_pp"):
                        self.assertEqual(b[method][col], b[control][col])
                if k == "all":
                    # The ordinary pool mixes stopping counts. The 0.3/24 row uses
                    # separate conditional draws and cannot reconstruct this pool.
                    expected = wide["bias_pp"]
                    if t == 0.4:
                        cell = bank[name, panel, t, 36]
                        correction = cell["stable"]["bias_pp"] - cell["joint"]["bias_pp"]
                        expected += wide["stopped36"] * correction / wide["trials"]
                    if t != 0.3 or not wide["stopped24"]:
                        self.assertAlmostEqual(b["rollback"]["bias_pp"], expected)
                    else:
                        self.assertLessEqual(
                            abs(b["rollback"]["bias_pp"] - expected), 100 * wide["stopped24"] / wide["trials"]
                        )
                else:
                    ref = b["stable" if (t, k) in rule.ROLLBACK else "joint"]
                    self.assertEqual(b["rollback"]["bias_pp"], ref["bias_pp"])
                    self.assertEqual(b["rollback"]["rmse_pp"], ref["rmse_pp"])
                    self.assertAlmostEqual(new["width_pp"], 2 * rule.parameters()[t, k][0])
                    self.assertGreaterEqual(new["coverage_pct"], 95)
                    self.assertEqual(new["boards"], max(k, rule.previous.PREFIX[t]))
                    self.assertEqual(
                        new["records"], 9 * rule.previous.PREFIX[t] + 3 * max(0, k - rule.previous.PREFIX[t])
                    )

    def test_comparison_and_controls(self):
        rows = read("aggregate")
        for g, ref, n in (("loss13", "stable", 13), ("loss7", "stable", 7), ("loss11", "partial", 11)):
            block = {r["method"]: r for r in rows if r["group"] == g and r["sample"] == "pooled"}
            self.assertEqual(block["taper"]["cells"], n)
            self.assertEqual(block["taper"]["vs_joint_losses"], 0)
            for col in ("abs_bias_pp", "rmse_pp", "width_pp", f"vs_{ref}_losses"):
                self.assertLess(block["taper"][col], block["joint"][col])
        for cohort in rule.COHORTS:
            block = {
                r["method"]: r
                for r in rows
                if r["group"] == "stops" and r["sample"] == "pooled" and r["cohort"] == cohort
            }
            for col in ("abs_bias_pp", "rmse_pp", "width_pp", "coverage_mean"):
                self.assertLess(block["taper"][col], block["joint"][col])
        prior = next(
            r for r in rows if r["group"] == "loss19" and r["sample"] == "pooled" and r["method"] == "taper"
        )
        self.assertEqual(prior["vs_tilt_free_wins"], 19)

    def test_paired_reproduction(self):
        rows = read("pairs")
        self.assertEqual(len(rows), 93)
        for phase, name in [("historical", "history"), ("evaluation", "diagnosis")]:

            def key(r):
                return tuple(
                    r[k] for k in ("group", "change", "panel", "target", "stop", "reference", "method")
                )

            match = {key(r): r for r in read(name) if r["sample"] == "pooled"}
            for r in rows:
                if r["phase"] != phase:
                    continue
                other = match[key(r)]
                for col in ("trials", "previous_bias", "previous_rmse", "bias_pp", "rmse_pp"):
                    self.assertAlmostEqual(r[col], other[col], places=11)
                self.assertAlmostEqual(
                    r["increment_variance"] + r["twice_covariance"], other["variance_change"]
                )
                self.assertAlmostEqual(-r["mse"], other["mse_change"])

    def test_reports(self):
        for group, n in [("loss13", 13), ("loss7", 7), ("loss11", 11)]:
            out = cli("--view", "aggregate", "--group", group, "--method", "taper")
            self.assertEqual(out.returncode, 0, out.stderr)
            self.assertEqual(json.loads(out.stdout)[0]["cells"], n)
        self.assertEqual(cli("--view", "summary", "--group", "loss7").returncode, 2)
