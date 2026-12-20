"""External panel, distinct assignments, conditional denominators and frozen cost controls."""

import json
import math
import subprocess
import sys
import unittest
from pathlib import Path
from statistics import fmean
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import m3_48 as cli
import m3_48_source as source

try:
    import numpy as np

    import m3_48_study as study
except ModuleNotFoundError as exc:
    if exc.name not in ("numpy", "scipy"):
        raise
    np = None


def record(i, uid=1):
    raw = f"# mcuid:0x00000000\n# temperature:31.22\n# cpuid:0x{uid:024x}\n"
    return raw.encode() + (((" ".join([f"{i:02X}"] * 16)) + "\n") * 4096).encode()


def pooled(table, method):
    return [r for r in cli.read(table) if r["sample"] == "pooled" and r["method"] == method]


class Source(unittest.TestCase):
    def test_manifest(self):
        rows = source.manifest()
        self.assertEqual(len(rows), 154)
        self.assertEqual(sum(int(r["bytes"]) for r in rows), 13741472576)
        self.assertTrue(all(r["archive"].startswith("m3-") for r in rows))
        with self.assertRaises(ValueError):
            source.unique([(i,) for i in range(153)] + [(0,)])

    def test_log_order_and_id(self):
        samples = [(f"./{i // 12 + 9}.log.gz_{i % 12}.txt", record(i)) for i in range(23)]
        uid, n, contig, rows = source.earliest(reversed(samples))
        self.assertEqual((int(uid, 16), n, contig), (1, 23, False))
        self.assertEqual([r[0] for r in rows], list(range(19)))
        for bad in (samples[:18], samples + [samples[0]], samples + [("12.log.gz_0.txt", record(24, 2))]):
            with self.assertRaises(ValueError):
                source.earliest(bad)
        for data in (record(0, 0), record(1)[:-2], record(1).replace(b" 01", b" gg", 1)):
            with self.assertRaises(ValueError):
                source.decode(data)


@unittest.skipIf(np is None, "Replay dependencies")
class Replay(unittest.TestCase):
    def test_distances(self):
        records = [bytes([0]) * 65536] * 8 + [bytes([255]) * 65536]
        pairs = source.pair_rates(records)
        self.assertEqual(len(pairs), 36)
        self.assertEqual((pairs == 100).sum(), 8)
        self.assertEqual(pairs.sum(), 800)

    def test_lock_and_disjoint_seeds(self):
        study.verify_model()
        seeds = [
            study.block_seed(seed, i, b, extra=extra)
            for seed in study.SEEDS.values()
            for i in range(2)
            for extra in (False, True)
            for b in range(50 if extra else 5)
        ]
        self.assertEqual(len(set(seeds)), 220)
        self.assertEqual([study.prefix(154, t) for t in study.TARGETS], [36, 30, 24, 24])
        with self.assertRaises(ValueError):
            study.prefix(96, 0.2)

    def test_cost_masks(self):
        ids, cols, _ = study.draw(np.zeros((154, 84)), 92041, 6000)
        for row in ids[:5]:
            self.assertEqual(len(set(row)), 48)
        ns = np.repeat([24, 36, 48], 2000)
        fixed, proposed = study.requests(cols, ns, 0.2, 401)
        a = study.invoice(proposed, 2)
        self.assertEqual(a[0].tolist(), [36, 324, 360])
        self.assertEqual(a[-1, 0], 48)
        self.assertEqual(a[-1, 1], 360)
        b = study.invoice(fixed, 2)
        for k, expect in [(24, 338), (36, 346), (48, 358 + 2 / 3)]:
            self.assertAlmostEqual(float(b[ns == k, 1].mean()), expect, delta=0.5)
        np.testing.assert_array_equal(study.invoice(fixed, 11)[:, 2] - b[:, 2], 9 * b[:, 0])
        self.assertTrue(np.all(b[:, 0] == np.maximum(ns, 46)))

    def test_bound_and_unsupported(self):
        x = np.random.default_rng(41).uniform(1, 2, (154, 84))
        _, _, z = study.draw(x, 13, 2000)
        for k in (24, 36):
            bound = study.se_bound(x, k)
            self.assertLess(bound, 0.2)
            self.assertLessEqual((z[:, :k].std(1, ddof=1) / math.sqrt(k)).max(), bound)
        with self.assertRaises(ValueError):
            study.classify([1, 0], True)
        self.assertEqual(study.classify([0, 0], True), "impossible")
        self.assertEqual(study.classify([0, 0]), "unobserved")
        self.assertEqual(study.classify([4000, 2999]), "partial")
        self.assertEqual(study.classify([3000, 3000]), "complete")

    def test_missing_and_conditional(self):
        pairs = np.full((154, 36), 3.0)
        f = pairs.mean(1)
        x = np.full((154, 84), 3.0)
        with patch.object(study, "PROPOSALS", 1):
            selected, n = study.conditional(pairs, f, x, 0, 34, [(0.2, 24), (0.2, 36)])
        self.assertEqual(n, {(0.2, 24): 3000, (0.2, 36): 20000})
        self.assertEqual(len(selected[0.2, 24]), 3000)
        self.assertEqual(len(selected[0.2, 36]), 0)
        self.assertIsNone(next(study.metrics(selected[0.2, 36], 3, 24))["coverage_pct"])


class Tables(unittest.TestCase):
    def test_audit_and_costs(self):
        (a,) = cli.read("audit")
        self.assertEqual([a[k] for k in ("boards", "unique_ids", "verified_archives")], [154] * 3)
        self.assertEqual(a["bits"], 524288)
        for control, changed in zip(pooled("cost", "robust"), pooled("cost", "balanced"), strict=True):
            for key in ("window", "target", "peak", "boards", "records", "cycles", "trials"):
                self.assertEqual(control[key], changed[key])
            self.assertLessEqual(changed["peak"], 48)
            self.assertEqual(changed["trials"], 100000)
        rows = {
            r["method"]: r for r in cli.read("savings") if r["sample"] == "pooled" and r["target"] == "all"
        }
        for key in ("cycles", "records", "boards"):
            self.assertAlmostEqual(
                rows["balanced"][key + "_saving_pct"],
                100 * (1 - rows["balanced"][key] / rows["fixed46"][key]),
            )

    def test_denominators_and_coverage(self):
        for m in ("robust", "balanced", "range", "guard", "natural"):
            ordinary = pooled("natural", m)
            reached = pooled("reached", m)
            scored = pooled("stops", m)
            self.assertEqual((len(ordinary), len(reached), len(scored)), (8, 24, 24))
            for row in ordinary:
                parts = [r for r in reached if (r["window"], r["target"]) == (row["window"], row["target"])]
                self.assertEqual(sum(r["trials"] for r in parts), 100000)
                self.assertEqual(sum(r["hits"] for r in parts), row["hits"])
                for key, power in [("bias_pp", 1), ("rmse_pp", 2), ("width_pp", 1)]:
                    weighted = sum(r["trials"] * r[key] ** power for r in parts if r["trials"]) / 100000
                    self.assertAlmostEqual(weighted, row[key] ** power, places=10)
            for r in scored:
                if r["status"] != "complete":
                    self.assertIsNone(r["observed95"])
                    self.assertIsNone(r["lower95"])
                elif r["kind"] == "conditional":
                    self.assertEqual(r["trials"], 6000)
                if r["trials"]:
                    self.assertAlmostEqual(r["coverage_pct"], 100 * r["hits"] / r["trials"])
                else:
                    self.assertIsNone(r["coverage_pct"])
            for row in pooled("summary", m):
                block = (
                    ordinary
                    if row["group"] == "natural"
                    else [r for r in scored if row["group"] in ("stops", str(r["stop"]))]
                )
                valid = [r for r in block if r["status"] == "complete"]
                self.assertEqual(row["planned"], len(block))
                self.assertEqual(row["complete"], len(valid))
                self.assertEqual(row["observed95"], sum(r["coverage_pct"] >= 95 for r in valid))
                for field in ("abs_bias_pp", "rmse_pp", "width_pp"):
                    if len(block) == len(valid):
                        self.assertAlmostEqual(row[field], fmean(r[field] for r in valid))
                    else:
                        self.assertIsNone(row[field])

    def test_frozen_width_and_comparison(self):
        trims = {
            (0.2, 48): 0.018,
            (0.3, 48): 0.02,
            (0.4, 36): 0.015,
            (0.4, 48): 0.025,
            (0.5, 24): 0.025,
            (0.5, 36): 0.03,
            (0.5, 48): 0.035,
        }
        for name in ("reached", "stops"):
            for b, r in zip(pooled(name, "balanced"), pooled(name, "robust"), strict=True):
                self.assertEqual(b["trials"], r["trials"])
                self.assertLessEqual(b["hits"], r["hits"])
                if b["trials"]:
                    trim = trims.get((r["target"], r["stop"]), 0)
                    self.assertAlmostEqual(r["width_pp"] - b["width_pp"], 2 * trim)
                    if not trim:
                        self.assertEqual(r["rmse_pp"], b["rmse_pp"])
                        self.assertEqual(r["bias_pp"], b["bias_pp"])
        for r in cli.read("paired"):
            self.assertAlmostEqual(
                -r["mse"], r["increment_variance"] + r["twice_covariance"] + r["square_change"]
            )
        summary = {
            r["method"]: r for r in cli.read("summary") if r["sample"] == "pooled" and r["group"] == "natural"
        }
        for r in cli.read("uncertainty"):
            key = r["metric"] + "_pp"
            self.assertAlmostEqual(r["delta_pp"], summary["balanced"][key] - summary["robust"][key])

    def test_trace_and_reachability(self):
        (audit,) = cli.read("audit")
        self.assertEqual(audit["first_19_contiguous"], 154)
        for frame in cli.read("frames"):
            self.assertLess(frame["se24_bound_pp"], 0.2)
        rows = pooled("stops", "balanced")
        self.assertEqual(sum(r["status"] == "impossible" for r in rows), 16)
        self.assertTrue(all(r["reached"] == 100000 if r["stop"] == 24 else r["reached"] == 0 for r in rows))
        trace = cli.read("trace")
        for method in ("balanced", "robust", "guard", "natural"):
            for cell in pooled("natural", method):
                (stage,) = [
                    r
                    for r in trace
                    if r["stage"] == method
                    and r["target"] == cell["target"]
                    and r["window"] == cell["window"]
                ]
                self.assertAlmostEqual(stage["bias_pp"], cell["bias_pp"])
                self.assertAlmostEqual(stage["rmse_pp"], cell["rmse_pp"])
                if method == "balanced":
                    self.assertLess(stage["max_upper_pct"], stage["truth_pct"])
                    self.assertEqual(stage["below_reference"] + cell["hits"], cell["trials"])

    def test_offline_cli(self):
        for args, expected in [
            (("--group", "natural"), 5),
            (("--view", "trace"), 64),
            (("--view", "stops", "--method", "balanced"), 24),
            (("--view", "savings", "--target", "all"), 3),
        ]:
            data = subprocess.check_output(
                [sys.executable, "-BS", "src/m3_48.py", "--format", "json", *args], cwd=ROOT
            )
            self.assertEqual(len(json.loads(data)), expected)
