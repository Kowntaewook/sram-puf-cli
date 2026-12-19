"""Check the new interval, fixed comparison groups, capped observations and paired replays."""

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from unittest.mock import patch

import joint48_method
import margin48_method as xmc
import select48_external as rule
import select48_report as report
from select48_design import CELLS, COHORTS, DEFER
from select48_report import read

try:
    import numpy as np

    import strata48_study as legacy
    from select48_batch import predictions
    from select48_draw import matched
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args):
    return subprocess.run(
        [sys.executable, "-BS", "src/select48.py", "--format", "json", *args],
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

    def test_threshold_and_direction(self):
        self.assertEqual(set(rule.parameters()), set(CELLS))
        self.assertTrue(all(len(c) == 22 for c in rule.parameters().values()))
        terms = [0.0] * 40
        params = {(0.4, 36): (0.0, 1.0, *([0.0] * 20))}
        with patch.object(rule, "parameters", return_value=params):
            for d in (-1e-9, 0, 1e-9):
                self.assertEqual(rule.decision(0.4, 36, 3.0, 3.0 + d, 3.0, 3.0, terms), d > 0)
            params[0.4, 36] = (0.0, 0.0, *([0.0] * 20))
            self.assertFalse(rule.decision(0.4, 36, 3.0, 3.25, 3.0, 3.0, terms))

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
            b, flags = predictions(y, z, 345, t, k)
            for j in range(len(y)):
                p, m, joint, stable = [b[v][0][j] for v in ("taper", "margin", "joint", "stable")]
                cols = rule.prior.features(y[j].tolist(), z[j].tolist(), t, k, p, joint, stable)
                self.assertEqual(rule.decision(t, k, p, m, joint, stable, cols), flags[j])
                self.assertEqual(b["select"][0][j], m if flags[j] else p)
            self.assertEqual(b["select"][2].tolist(), b["margin"][2].tolist())
            np.testing.assert_allclose(b["select"][1] - b["select"][0], rule.prior.parameters()[t, k][0])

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
                    results, applied = predictions(f[ids[i : i + 1, :n]], x[i : i + 1, :k], len(f), t, k)
                    self.assertEqual(row["correction_applied"], applied[0])
                    batch = results["select"]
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
        for name, counts in zip(COHORTS["additional"], ([6, 11, 0, 3], [7, 3, 0, 10]), strict=True):
            a, b = matched([(f, ids), (f[::-1], ids)], name)
            np.testing.assert_array_equal(a[1], b[1])
            missing = np.setdiff1d(ids, a[1])
            self.assertEqual(len(missing), 20)
            np.testing.assert_array_equal(np.bincount(missing // 30), counts)


class Replay(unittest.TestCase):
    def test_frozen(self):
        old = read("history")
        self.assertEqual(len(old), 456)
        reg = [r for r in old if r["group"] == "loss35"]
        self.assertEqual(len(reg), 35)
        self.assertEqual(sum(r["stop"] == 36 for r in reg), 22)
        self.assertEqual(sum(r["supported_loss"] for r in reg), 19)
        self.assertEqual(sum(r["fresh_loss"] * r["confirm_loss"] for r in reg), 29)
        self.assertEqual(len(report.labels()["affected68"]), 68)
        original = [r for r in old if r["previous"]]
        self.assertEqual(len(original), 408)
        self.assertAlmostEqual(sum(r["defer_abs_change"] for r in original), 0.1300797, places=6)
        for r in old:
            self.assertAlmostEqual(
                r["mse_change"], r["increment_variance"] + r["twice_covariance"] + r["bias_square_change"]
            )

    def test_paired_controls(self):
        rows = read("external")
        decisions = read("decisions")
        self.assertEqual(len(decisions), 3 * 21 * 32)
        for sample in report.SAMPLES:
            bank = report.history.prior.external_cells(rows, sample)
            self.assertEqual(len(bank), 21 * 32)
            for d in (row for row in decisions if row["sample"] == sample):
                key = report.key(d)
                t, k = key[-2:]
                b = bank[key]
                self.assertEqual(set(b), set(report.EXTERNAL))
                ref = b["margin"]
                self.assertEqual(d["applied"] + d["deferred"], ref["trials"])
                self.assertEqual(d["better_apply"] + d["better_defer"] + d["ties"], ref["trials"])
                self.assertAlmostEqual(
                    d["accuracy_pct"],
                    100 * (d["correct_apply"] + d["correct_defer"]) / (d["trials"] - d["ties"]),
                )
                self.assertLessEqual(d["correct_apply"], d["applied"])
                self.assertLessEqual(d["correct_defer"], d["deferred"])
                for r in b.values():
                    self.assertLessEqual(r["peak"], 48)
                    for f in ("records", "peak", "boards", "trials", "stopped24", "stopped36", "stopped48"):
                        self.assertEqual(r[f], ref[f])
                    self.assertEqual(r["hits"] + r["above"] + r["below"], r["trials"])
                for m in ("select", "defer", "defer40", "never"):
                    self.assertEqual(b[m]["width_pp"], ref["width_pp"])
                for field in ("bias_pp", "rmse_pp"):
                    self.assertEqual(b["never"][field], b["taper"][field])
                    if k != "all":
                        self.assertEqual(
                            b["defer"][field], b["taper" if (t, k) in DEFER else "margin"][field]
                        )
                        self.assertEqual(
                            b["defer40"][field], b["taper" if (t, k) == (0.4, 36) else "margin"][field]
                        )
                if k == "all":
                    self.assertEqual(ref["trials"], 100000 if sample == "pooled" else 50000)
                    self.assertEqual(ref["trials"], sum(ref[f"stopped{j}"] for j in report.STOPS))
                else:
                    n = joint48_method.PREFIX[t]
                    self.assertEqual(ref["boards"], max(n, k))
                    self.assertEqual(ref["records"], 9 * n + 3 * max(0, k - n))
                    if ref["kind"] == "conditional":
                        self.assertEqual(ref["trials"], 6000 if sample == "pooled" else 3000)

    def test_paired_errors(self):
        def ident(r):
            return report.key(r) + (r["reference"],)

        pairs = read("pairs")
        self.assertEqual(len(pairs), 1512)
        self.assertEqual(len(set(map(ident, pairs))), 1512)
        match = {ident(r): r for r in read("diagnosis") if r["sample"] == "pooled"}
        for r in pairs:
            b = match[ident(r)]
            for field in ("bias_pp", "rmse_pp", "previous_bias", "previous_rmse", "trials"):
                self.assertAlmostEqual(r[field], b[field], places=11)
            self.assertAlmostEqual(-r["mse"], b["mse_change"])
            self.assertAlmostEqual(r["increment_variance"] + r["twice_covariance"], b["variance_change"])

    def test_xmc_pairing(self):
        for f, n in report.SIZES.items():
            data = read(f)
            for s in report.SAMPLES:
                bank = report.by_cell(data, s)
                self.assertEqual(len(bank), n)
                for b in bank.values():
                    old, new = b["margin"], b["select"]
                    for k in ("bias_pp", "rmse_pp", "trials"):
                        self.assertEqual(old[k], new[k])
                    self.assertAlmostEqual(new["width_pp"], old["width_pp"])
                    self.assertEqual(new["hits"], old["hits"])
        cost = read("cost")

        def invoice(m):
            return [{k: v for k, v in r.items() if k != "method"} for r in cost if r["method"] == m]

        self.assertEqual(len(invoice("margin")), 288)
        self.assertEqual(invoice("margin"), invoice("select"))
        self.assertLessEqual(max(r["peak"] for r in cost), 48)

    def test_exact_coverage(self):
        for f, n in [("stops", 888), ("external_stops", 168)]:
            rows = [
                r
                for r in read(f)
                if r["method"] == "select" and r["sample"] == "pooled" and r["stop"] in report.STOPS
            ]
            self.assertEqual(len(rows), 3)
            for r in rows:
                self.assertEqual((r["cells"], r["observed95"], r["invalid"]), (n, n, 0))
                self.assertGreaterEqual(r["coverage_min"], 95)
                self.assertGreaterEqual(r["global_low_pct"], 95)

    def test_primary_metrics(self):
        rows = read("aggregate")
        for sample in report.SAMPLES:
            for group in ("loss35", "previous", "established", "additional", "combined"):
                block = {
                    r["method"]: r
                    for r in rows
                    if r["sample"] == sample
                    and (r["group"] == group or (r["cohort"] == group and r["group"] == "stops"))
                }
                for ref in ("margin",) if group == "loss35" else ("margin", "defer"):
                    for metric in ("abs_bias_pp", "rmse_pp"):
                        self.assertLess(
                            block["select"][metric], block[ref][metric], (sample, group, ref, metric)
                        )
        rows = read("breakdown")
        old = [r for r in rows if r["group"] == "loss35" and r["reference"] == "taper"]
        self.assertEqual(sum(r["cells"] for r in old), 35)
        self.assertEqual(sum(r["losses"] for r in old), 20)
        self.assertEqual(sum(r["prior_losses"] for r in old), 33)
        tight = next(r for r in old if r["target"] == 0.2 and r["stop"] == 36)
        self.assertEqual(tight["losses"], 9)
        self.assertLess(tight["accuracy_pct"], tight["never_pct"])

    def test_selector_folds(self):
        data = read("folds")
        self.assertEqual(len(data), 8 * 2 * 12 * 3)
        self.assertEqual({r["change"] for r in data}, set(COHORTS["known"]))
        for name in COHORTS["known"]:
            for t, k in CELLS:
                rows = [r for r in data if (r["change"], r["target"], r["stop"]) == (name, t, k)]
                self.assertEqual(len(rows), 6)
                self.assertEqual({r["method"] for r in rows}, {"never", "margin", "select"})
                self.assertEqual(len({(r["model"], r["pos_cut"], r["neg_cut"]) for r in rows}), 1)
                self.assertTrue(all(r["width_pp"] == 2 * rule.prior.parameters()[t, k][1] for r in rows))

    def test_reports(self):
        for name, n in [("loss35", 35), ("prior207", 207), ("affected68", 68)]:
            out = cli("--view", "aggregate", "--group", name, "--method", "select")
            self.assertEqual(out.returncode, 0, out.stderr)
            self.assertEqual([r["cells"] for r in json.loads(out.stdout)], [n])
        self.assertEqual(
            cli("--view", "aggregate", "--sample", "pooled", "--method", "missing").returncode, 2
        )
