"""Locked primary exclusions, sensitivity estimates, and denominators."""

import json
import subprocess
import sys
import unittest
from collections import Counter
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import external51 as cli
import external51_source as source

try:
    import numpy as np
except ImportError:
    np = None


class Tables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = cli.read("cells")

    def test_no_surrogate_primary(self):
        self.assertEqual(len(source.manifest()), 257)
        self.assertEqual(
            Counter(r["source"] for r in cli.read("audit")),
            dict(zip(source.SOURCES, source.SIZES, strict=True)),
        )
        self.assertEqual(sum(int(r["distinct"]) < 20 for r in cli.read("audit")), 4)
        data = [r for r in cli.read("eligibility") if r["method"] in ("block48", "quota48")]
        self.assertEqual(len(data), 10)
        self.assertTrue(all(r["status"] == "inapplicable" for r in data))
        self.assertFalse(any(r["method"] in ("block48", "quota48") for r in self.rows))

    def test_support_and_cost(self):
        costs = cli.read("cost")
        self.assertEqual(len(costs), 1536)
        keys = ("scenario", "repeat", "method", "source", "target")
        bills = {tuple(r[k] for k in keys): r for r in costs}
        self.assertEqual(len(bills), len(costs))
        for r in costs:
            self.assertLessEqual(float(r["boards"]), int(r["peak"]))
            self.assertLessEqual(int(r["peak"]), 48)
            self.assertEqual(int(r["trials"]), 20000)
            if r["source"] == "mix":
                for prefix, counts in [("stop", (24, 36, 48)), ("paid", (24, 30, 36, 46, 48))]:
                    self.assertEqual(sum(int(r[prefix + str(k)]) for k in counts), 20000)
        self.assertEqual(len(self.rows), 8112)
        for r in self.rows:
            bill = bills[tuple(r[k] for k in keys)]
            k = r["stop"]
            key = "trials" if not k else ("stop" if r["group"] == "stops" else "paid") + k
            self.assertEqual(bill[key], r["ordinary"])
            if r["supported"] == "0":
                self.assertEqual(r["coverage_pct"], "")
                self.assertEqual(r["status"], "unresolved")
                self.assertEqual(int(r["proposals"]), 300000)
                self.assertLess(int(r["accepted"]), 3000)
            else:
                v = int(r["trials"])
                self.assertGreaterEqual(v, 3000)
                self.assertAlmostEqual(100 * int(r["hits"]) / v, float(r["coverage_pct"]))
                self.assertLessEqual(float(r["low_pct"]), float(r["coverage_pct"]))

    def test_same_points_and_failure(self):
        def subset(name, i):
            return [
                r for r in self.rows if r["method"] == name and r["repeat"] == str(i) and r["group"] == "paid"
            ]

        for i in (0, 1):
            a, b = subset("narrow", i), subset("grouped", i)
            self.assertEqual(len(a), 264)
            self.assertEqual(sum(float(x["coverage_pct"]) >= 95 for x in a), 55)
            self.assertEqual(sum(float(x["coverage_pct"]) >= 95 for x in b), (134, 131)[i])
            for x, y in zip(a, b, strict=True):
                for key in ("scenario", "stop", "target", "bias_pp", "rmse_pp", "pilot_triples"):
                    self.assertEqual(x[key], y[key])
                self.assertLessEqual(int(x["hits"]), int(y["hits"]))
            self.assertEqual(sum(x["supported"] == "0" for x in subset("six", i)), 78)

    def test_exhaustive_rmse(self):
        for name, expected in [("grouped", 0.1664334), ("pooled", 0.1883017)]:
            rows = [r for r in cli.read("diagnostic") if r["method"] == name and r["group"] == "paid"]
            self.assertEqual(sum(int(r["pilot_triples"]) for r in rows), 24 * 4 * 20825)
            self.assertAlmostEqual(fmean(float(r["rmse_pp"]) for r in rows), expected, places=6)
            for r in rows:
                self.assertAlmostEqual(
                    float(r["rmse_pp"]) ** 2, float(r["between_pp2"]) + float(r["within_pp2"])
                )

    def test_cli(self):
        result = subprocess.check_output(
            [
                sys.executable,
                "-B",
                str(ROOT / "src/external51.py"),
                "--source",
                "esp",
                "--repeat",
                "1",
                "--phase",
                "raw",
                "--format",
                "json",
            ]
        )
        self.assertEqual({r["method"] for r in json.loads(result)}, {"full6", "sample6"})


@unittest.skipIf(np is None, "NumPy required to regenerate")
class Design(unittest.TestCase):
    def test_frozen_and_pairs(self):
        import external51_study as st

        source.verify()
        data = [bytes((i,)) for i in range(20)]
        pairs = st.matrix(data)
        self.assertEqual(pairs.shape, (24, 36))
        self.assertEqual(pairs[0, 0], 25)
        for i, w in enumerate(st.WINDOWS):
            self.assertEqual(len(set(w)), 9)
            self.assertEqual(pairs[i, 0], 12.5 * (w[0] ^ w[1]).bit_count())

    def test_all_pilots(self):
        import external51_study as st

        y = np.linspace(0, 7, 51)
        ids = np.arange(len(st.PILOTS))
        for t, k in st.decisions(y).items():
            for j in ids[::103]:
                self.assertEqual(k[j], st.quota48.decide(y[st.PILOTS[j]].tolist(), t))
        ranks = np.random.default_rng(123).random((len(ids), 51))
        ranks[ids[:, None], st.PILOTS] = 2
        for b in (24, 30, 36, 48):
            picked, w = st.select(ids, b, ranks, True)
            all_ids = np.sort(np.column_stack([st.PILOTS, picked]), axis=1)
            self.assertTrue((np.diff(all_ids, axis=1) > 0).all())
            left, q = st.layout(b)
            for g in range(4):
                mask = st.LABELS[picked] == g
                np.testing.assert_array_equal(mask.sum(1), q[:, g])
                np.testing.assert_allclose((w * mask).sum(1), left[:, g])

    def test_analytic_and_simulated(self):
        import external51_study as st
        from external51_diagnostic import components, residuals

        y = np.linspace(0.5, 6.0, 51)
        x = y[:, None] + np.linspace(-0.2, 0.2, 84)
        left = residuals(y, x.var(1), st.LABELS)
        n, b = 24, 36
        var = sum(components(left, st.layout(b)[1], n, b))
        ids = np.full(12000, 100)
        result = st.transport(y, x, ids, n, b, np.random.default_rng(171))
        point = result["grouped"][0]
        np.testing.assert_array_equal(point, result["narrow"][0])
        self.assertAlmostEqual(point.var() / var[100], 1, delta=0.05)
        self.assertLess(abs(point.mean() - y.mean()), 5 * np.sqrt(var[100] / len(ids)))


if __name__ == "__main__":
    unittest.main()
