"""Check the XMC paired comparison, conditional sampling and live estimators."""

import json
import subprocess
import sys
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import strata48_external as external
import strata48_method as rule
import strata48_report as report
from strata48_report import read

try:
    import numpy as np

    import strata48_rare as sampler
    import strata48_replay as replay
    import strata48_study as study
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Live(unittest.TestCase):
    def test_cli(self):
        def run(*args, stdin=None):
            return subprocess.run(
                [sys.executable, '-BS', 'src/strata48.py', '--format', 'json', *args],
                input=stdin,
                capture_output=True,
                cwd=ROOT,
                text=True,
            )

        args = ['--input', '-', '--total', '143', '--target-rmse', '.5', '--stop', '24']
        example = (ROOT / 'examples/center48.json').read_text()

        def output(*params):
            return run(*args, *params, stdin=example)

        self.assertEqual(output().returncode, 2)
        self.assertEqual(output('--scope', 'xmc').returncode, 2)
        self.assertEqual(output('--scope', 'external', '--source', 'XMC2015').returncode, 2)
        self.assertEqual(output('--scope', 'external', '--width', 'compact').returncode, 2)
        self.assertEqual(output('--scope', 'xmc', '--source', 'XMC2016', '--width', 'compact').returncode, 2)
        (a,) = json.loads(output('--scope', 'external').stdout)
        self.assertEqual(a['method'], 'blocks')
        self.assertAlmostEqual(a['conditional_center_pct'], (a['lower_pct'] + a['upper_pct']) / 2)
        (b,) = json.loads(output('--scope', 'xmc', '--source', 'XMC2015').stdout)
        self.assertEqual(b['method'], 'strata')
        self.assertLessEqual(abs(b['adjustment_pp']), 0.175 * b['width_pp'] + 1e-12)
        data = json.loads(example)
        data['inventory'] = dict(labels=['A', 'B'] * 12, sizes=dict(A=65, B=78))
        example = json.dumps(data)
        (c,) = json.loads(output('--scope', 'external', '--width', 'compact').stdout)
        (d,) = json.loads(output('--scope', 'external').stdout)
        self.assertEqual(c['verification_pct'], d['verification_pct'])
        self.assertAlmostEqual(c['width_pp'], 0.875 * d['width_pp'])
        (e,) = json.loads(output('--scope', 'external', '--width', 'adaptive').stdout)
        self.assertAlmostEqual(e['width_pp'], external.adaptive(d['width_pp'], 0.5, 24))
        data['inventory']['sizes'] = dict(A=8, B=135)
        example = json.dumps(data)
        self.assertEqual(output('--scope', 'external').returncode, 2)
        self.assertEqual(len(json.loads(run('--view', 'diagnosis', '--group', 'loss2016').stdout)), 4)

    def test_permutation_tie(self):
        z = [0.1] * 48
        z[11], z[23] = 4.9, 10.1
        shift = external.permutation_change(z, 0.2, 48)
        self.assertAlmostEqual(shift, -0.4 / 9)
        if np is not None:
            self.assertAlmostEqual(replay.block_change(np.array([z]), 0.2, 48)[0], shift)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_stopped_normal_and_rare(self):
        # A synthetic score distribution with early and late stops at t=.4.
        rng = np.random.default_rng(727)
        s = np.repeat([1.0, 2.0, 4.0, 6.0], 30)[:, None] + rng.normal(0, 0.02, (120, 84))
        a, b = replay.prev.draw(len(s), 7836, 30000)
        labels = np.repeat([0, 1, 2], [25, 48, 47])
        sizes = np.array([25, 48, 47])
        count = 0
        for k in (24, 36):
            ids, cols, tries = sampler.conditional(s, 0.4, k, 3522 + k, 500)
            self.assertGreaterEqual(tries, 500)
            self.assertTrue((np.diff(np.sort(ids, axis=1), axis=1) > 0).all())
            np.testing.assert_array_equal(cols, np.tile(cols[:, :12], (1, 4)))
            z = s[ids, cols]
            self.assertTrue((replay.prev.stops(z, 0.4) == k).all())
            baseline = s[a, b][replay.prev.stops(s[a, b], 0.4) == k, :k]
            self.assertLess(abs(z[:, :k].mean() - baseline.mean()), 0.10)
            self.assertLess(abs(z[:, :k].std() - baseline.std()), 0.10)
            for t in rule.PREFIX:
                n = rule.PREFIX[t]
                y = s[ids[:, :n], 0]
                means = replay.inventory_center(y, labels[ids[:, :n]], sizes)
                for j in range(6):
                    est = external.inventory_change(y[j], labels[ids[j, :n]].tolist(), dict(enumerate(sizes)))
                    self.assertAlmostEqual(means[j], y[j].mean() + est)
                    count += 1
        self.assertEqual(count, 48)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_live_vs_batch(self):
        study.prev.verify()
        for p in rule.PANELS:
            (source,) = [q for q in rule.PANELS if q != p]
            for w in ('block_01', 'block_02', 'block_04'):
                with np.load(study.boot.DATA / (p.lower() + '.npz')) as df:
                    counts = df['counts'][:, df['windows'].tolist().index(w)].astype(float)
                pairs = 100 * counts / study.boot.metadata(p)['bits']
                ids, cols = study.draw(p, 2183, 3)
                f, x, v, stops = study.assignments(p, w, ids, cols)
                sizes = np.array([40, len(f) - 40])
                for t, ns in stops.items():
                    k, n = int(ns[0]), rule.PREFIX[t]
                    prefix = [
                        dict(
                            pairs_pct=pairs[ids[0, i]].tolist(),
                            mismatches=0,
                            triple=[h + 1 for h in study.boot.TRIPLES[cols[0, i]]],
                        )
                        for i in range(n)
                    ]
                    data = dict(prefix=prefix, continuation_pct=x[0, n:k].tolist())
                    scores = dict(study.scores(p, w, f, ids[:1], x[:1], v, {t: ns[:1]}))
                    for o in ['none'] if w == 'block_01' else ['none', 'block_07']:
                        r = rule.calculate(data, len(f), t, k, source, o)
                        value = scores[p + '_' + w, t, 'all', 'strata', o, source]
                        self.assertAlmostEqual(value[1], r['verification_pct'] - f.mean())
                        self.assertAlmostEqual(value[3], r['width_pp'])
                        if r['fallback']:
                            self.assertEqual(r['adjustment_pp'], 0)
                    estimators = {
                        m: (c[0], mid[0], h[0])
                        for m, c, mid, h in replay.predict(
                            f[ids[:1, :n]], x[:1, :k], ids[:1, :n], sizes, t, k
                        )
                    }
                    for m in ('blocks', 'inventory'):
                        if m == 'inventory':
                            data['inventory'] = dict(
                                labels=[int(j >= 40) for j in ids[0, :n]],
                                sizes=dict(enumerate(map(int, sizes))),
                            )
                            data['inventory'] = json.loads(json.dumps(data['inventory']))
                            data['inventory']['labels'] = list(map(str, data['inventory']['labels']))
                        r = external.calculate(data, len(f), t, k)
                        c, mid, h = estimators[m]
                        self.assertAlmostEqual(c, r['verification_pct'])
                        self.assertAlmostEqual(mid, r['conditional_center_pct'])
                        self.assertAlmostEqual(2 * h, r['width_pp'])
                        self.assertEqual(r['union_boards'], max(n, k))
                        self.assertEqual(r['records'], 9 * n + 3 * max(0, k - n))


class Tables(unittest.TestCase):
    def test_xmc(self):
        self.assertEqual(read('historical'), list(report.historical()))
        self.assertEqual(read('historical_gap'), list(report.gap_history()))
        summary, diagnosis = [], []
        for family, n in report.SIZES.items():
            rows = read(family)
            self.assertEqual(len(rows), 9 * n)
            summary.extend(report.summary(rows, family))
            diagnosis.extend(report.diagnosis(rows, family))
            by_sample = [report.by_cell(rows, s) for s in ('fresh', 'confirm', 'pooled')]
            for key, block in by_sample[-1].items():
                self.assertEqual({r['invalid'] for r in block.values()}, {0})
                self.assertEqual(len({r['width_pp'] for r in block.values()}), 1)
                for m, r in block.items():
                    self.assertNotEqual(r['panel'][:7], r['training'])
                    self.assertAlmostEqual(r['coverage_pct'], 100 * r['hits'] / r['trials'])
                    for col in ('hits', 'trials'):
                        self.assertEqual(r[col], sum(b[key][m][col] for b in by_sample[:2]))
                    for col, power in [('bias_pp', 1), ('rmse_pp', 2)]:
                        v = sum(b[key][m][col] ** power * b[key][m]['trials'] for b in by_sample[:2])
                        self.assertAlmostEqual(v / r['trials'], r[col] ** power)
                self.assertGreaterEqual(block['strata']['simultaneous_low_pct'], 95)
        self.assertEqual(summary, read('summary'))
        self.assertEqual(diagnosis, read('diagnosis'))
        for stop in (24, 36, 48):
            self.assertEqual(sum(r['stop'] == stop for r in diagnosis), 888)
        for g in ('total', 'loss2015', 'loss2016'):
            _, a, b = [
                r
                for r in summary
                if r['group'] == g and r['sample'] == 'pooled' and r['family'] == 'complete'
            ]
            for c in ('abs_bias_pp', 'rmse_pp'):
                self.assertLess(b[c], a[c])
            if g != 'total':
                self.assertEqual(b['both'], 4)

    def test_sources_and_cost(self):
        rows = read('sensitivity')
        self.assertEqual(rows, list(report.sensitivity(read('complete') + read('deletion'))))
        self.assertEqual(read('gaps'), list(report.gaps(rows)))
        for p in rule.PANELS:
            _, a, b = [r for r in read('gaps') if r['training'] == p]
            for c in ('gap_bias', 'gap_rmse', 'max_gap_rmse', 'max_eval_rmse', 'max_eval_bias'):
                self.assertLess(b[c], a[c])
        self.assertEqual(read('budget'), list(report.budgets()))
        costs = read('cost')
        self.assertEqual(len(costs), 288 * 5)
        for r in costs:
            self.assertLessEqual(r['peak'], 48)
            if r['method'] != 'fixed46':
                self.assertIn(dict(r, method='balanced'), costs)
        self.assertEqual(sum(r['retained'] for r in read('proposals')), 4 * (90000 * 3 + 15000 * 8))

    def test_external(self):
        seeds = set()
        for prefix, method in [('', 'inventory'), ('tight_', 'compact'), ('adaptive_', 'adaptive')]:
            rows = read(prefix + 'external')
            ref = read(prefix + 'external_summary')
            self.assertEqual(len(rows), 480)
            self.assertEqual(ref, list(report.external_summary(rows)))
            prop = read(prefix + 'external_proposals')
            self.assertEqual(len(prop), 20)
            for r in prop:
                self.assertNotIn(r['seed'], seeds)
                seeds.add(r['seed'])
                self.assertEqual(r['accepted'], 6000)
                self.assertGreaterEqual(r['proposals'], 6000)
            blocks = defaultdict(dict)
            for r in rows:
                size = sum(r['stopped' + str(j)] for j in (24, 36, 48))
                n = rule.PREFIX[r['target']]
                self.assertEqual(size, 200000 if r['sample'] == 'pooled' else 100000)
                if r['stop'] == 'all':
                    self.assertEqual(r['trials'], size)
                    self.assertAlmostEqual(
                        r['boards'], sum(max(n, j) * r['stopped' + str(j)] for j in (24, 36, 48)) / size
                    )
                elif r['kind'] == 'conditional':
                    self.assertEqual(r['trials'], 12000 if r['sample'] == 'pooled' else 6000)
                else:
                    self.assertEqual(r['trials'], r['stopped' + str(r['stop'])])
                self.assertEqual(r['hits'] + r['above'] + r['below'], r['trials'])
                self.assertEqual(r['invalid'], 0)
                self.assertLessEqual(r['peak'], 48)
                self.assertAlmostEqual(r['records'], 9 * n + 3 * (r['boards'] - n))
                self.assertAlmostEqual(100 * r['hits'] / r['trials'], r['coverage_pct'])
                blocks[r['panel'], r['sample'], r['target'], r['stop']][r['method']] = r
            for (panel, s, t, k), block in blocks.items():
                self.assertEqual(len(block), 5)
                for c in ('boards', 'records', 'trials', 'kind'):
                    self.assertEqual(len({r[c] for r in block.values()}), 1)
                for m in ('blocks', method):
                    a, b = block[m], block[m + '_stop']
                    self.assertEqual(a['hits'], b['hits'])
                    self.assertEqual(b['hits'], b['centered_hits'])
                    self.assertEqual(a['width_pp'], b['width_pp'])
                    if s == 'pooled':
                        # The frozen constant reduction failed one cell. Preserve that result.
                        if m == 'compact' and panel == 'AuthentiMem_11_19' and t == 0.2 and k == 36:
                            self.assertEqual(a['hits'], 11371)
                            self.assertLess(a['coverage_pct'], 95)
                        else:
                            self.assertGreaterEqual(a['coverage_pct'], 95)
                        for field in ('trials', 'hits', 'invalid'):
                            self.assertEqual(
                                a[field],
                                sum(blocks[panel, part, t, k][m][field] for part in ('fresh', 'confirm')),
                            )


if __name__ == '__main__':
    unittest.main()
