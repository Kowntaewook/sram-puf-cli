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
import natural48_external as rule
import natural48_report as report
from natural48_design import EXTRA, KNOWN, METHODS
from natural48_report import read
from pool48_design import CELLS

try:
    import numpy as np

    import strata48_study as legacy
    from natural48_batch import predictions
    from natural48_draw import matched
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def cli(*args):
    return subprocess.run(
        [sys.executable, "-BS", "src/natural48.py", "--format", "json", *args],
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

    def test_changes(self):
        self.assertAlmostEqual(rule.adjust(0.2, 24, 4, 4.003, 0.2, 0.15, 0.1), 3.9955)
        self.assertAlmostEqual(rule.adjust(0.3, 24, 4, 4.003, 0.2, 0.15, 0.1), 4.003)
        self.assertAlmostEqual(rule.adjust(0.5, 48, 3.7, 3.8, 0.29, 0.2, 0.01), 3.803)
        self.assertAlmostEqual(rule.adjust(0.4, 36, 3.7, 3.8, 0.30, 0.2, 0.025), 3.725)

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
            b = predictions(y, z, 345, t, k)
            for j in range(len(y)):
                obs = y[j].tolist() + z[j, n:].tolist()
                middle = sum(1 <= x < 3 for x in obs) / len(obs)
                upper = sum(6 <= x < 9 for x in obs) / len(obs)
                tail = sum(x >= 9 for x in obs) / len(obs)
                s, g = (b[m][0][j] for m in ("shrink", "guard"))
                expected = rule.adjust(t, k, s, g, middle, upper, tail)
                self.assertAlmostEqual(b["natural"][0][j], min(100, max(0, expected)))
            for m in ["natural", "early", "late", "offset"]:
                np.testing.assert_array_equal(b[m][2], b["guard"][2])
            np.testing.assert_array_equal(b["natural"][0], b["late" if k == 48 else "early"][0])
            np.testing.assert_allclose(
                b["natural"][1] - b["natural"][0], rule.previous.prior.parameters()[t, k][0]
            )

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
                    self.assertAlmostEqual(row["guard_pct"], results["guard"][0][0])
                    self.assertAlmostEqual(row["shrink_pct"], results["shrink"][0][0])
                    batch = results["natural"]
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
        for name, (low, middle, upper) in EXTRA.items():
            a, b = matched([(f, ids), (f[::-1], ids)], name)
            np.testing.assert_array_equal(a[1], b[1])
            missing = np.setdiff1d(ids, a[1])
            np.testing.assert_array_equal(np.bincount(missing // 30), [low, middle, 0, upper])

    def test_cli(self):
        for args, n in [
            ([], 8),
            (["--view", "history", "--group", "loss146"], 146),
            (["--view", "diagnosis", "--reference", "guard", "--group", "loss146", "--outcome", "gain"], 94),
            (["--view", "aggregate", "--group", "48", "--method", "natural"], 1),
            (["--view", "fold_summary", "--scheme", "double", "--change", "all"], 3),
        ]:
            p = cli(*args)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertEqual(len(json.loads(p.stdout)), n)


class Replay(unittest.TestCase):
    def test_xmc_pairing(self):
        for f, n in report.SIZES.items():
            data = read(f)
            for s in report.SAMPLES:
                bank = report.old.by_cell(data, s)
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
        self.assertEqual(len(rows), 600)
        loss = [r for r in rows if r["group"] == "loss146"]
        self.assertEqual(
            [len(loss), sum(r["repeated"] for r in loss), sum(r["supported_loss"] for r in loss)],
            [146, 142, 114],
        )
        late = [r for r in loss if r["stop"] == 48]
        self.assertEqual(len(late), 45)
        self.assertTrue(all(r["variance_change"] < 0 < r["mse_change"] for r in late))
        for r in rows:
            self.assertAlmostEqual(r["mse_change"], r["variance_change"] + r["square_change"])
        a = read("attribution")
        self.assertEqual(len(a), 200)
        for r in a:
            self.assertAlmostEqual(
                r["late_contribution_pp"] + r["early_contribution_pp"], r["abs_bias_delta_pp"]
            )

    def test_matched_measurements(self):
        rows = read("external") + read("excluded")
        for sample in report.SAMPLES:
            bank = report.external_cells(rows, sample)
            self.assertEqual(len(bank), 27 * 32)
            for (name, _, t, k), b in bank.items():
                ref = b["select"]
                methods = METHODS
                if name in KNOWN:
                    methods += report.REFITS
                    if name != "middle20":
                        methods += report.DOUBLE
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
        self.assertEqual(len(pairs), 1728 + 960)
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
            ("external_stops", "natural", 216),
            ("refit_stops", "natural_refit", 64),
            ("double_stops", "natural_double", 56),
        ]:
            rows = [r for r in read(name) if r["method"] == m and r["stop"] in report.STOPS]
            self.assertEqual(len(rows), 9)
            for r in rows:
                self.assertEqual((r["cells"], r["observed95"], r["invalid"]), (n, n, 0))
                self.assertGreaterEqual(r["coverage_min"], 95)
                self.assertGreaterEqual(r["global_low_pct"], 95)

    def test_allocation_blocks(self):
        from collections import defaultdict

        blocks = defaultdict(list)
        for r in read("batches"):
            blocks[(*report.key(r)[:3], "all"), r["method"]].append(r)
        bank = report.external_cells(read("external"))
        self.assertEqual(len(blocks), 216 * 3)
        for (k, m), rows in blocks.items():
            v = bank[k][m]
            self.assertEqual(sum(r["trials"] for r in rows), 100000)
            self.assertAlmostEqual(sum(r["error_sum"] for r in rows) / 100000, v["bias_pp"])
            self.assertAlmostEqual(sum(r["squares"] for r in rows) / 100000, v["rmse_pp"] ** 2)
            for stop in report.STOPS:
                self.assertEqual(sum(r["trials"] for r in rows if r["stop"] == stop), v[f"stopped{stop}"])
        proposals = read("external_proposals")
        self.assertEqual(len({r["seed"] for r in proposals}), 540)
        self.assertTrue(all(r["accepted"] == 3000 for r in proposals))

    def test_transitions_on_same_draws(self):
        rows = read("transitions")
        self.assertEqual(len(rows), 600)
        self.assertEqual([sum(r[k] for r in rows) for k in ("guard_loss", "natural_loss")], [145, 62])
        self.assertEqual(
            [sum(r["transition"] == tag for r in rows) for tag in ("resolved", "new", "retained")],
            [99, 16, 46],
        )
        self.assertEqual(sum(r["natural_loss"] for r in rows if r["group"] == "loss146"), 43)

    def test_paired_endpoints(self):
        data = read("aggregate")
        for s in report.SAMPLES:
            for group in ("ordinary", 48, "stops", "loss146"):
                b = {
                    r["method"]: r
                    for r in data
                    if r["cohort"] == "established" and r["sample"] == s and r["group"] == group
                }
                for field in ("abs_bias_pp", "rmse_pp"):
                    self.assertLess(b["natural"][field], b["guard"][field])
                    if group != "loss146":
                        self.assertLess(b["natural"][field], b["shrink"][field])
                if group == "stops":
                    self.assertEqual(b["natural"]["vs_guard_same"], 200)
        for r in read("uncertainty"):
            if r["cohort"] == "established":
                self.assertLess(r["max_delete_pp"], 0)
                self.assertGreater(r["mcse_pp"], 0)
