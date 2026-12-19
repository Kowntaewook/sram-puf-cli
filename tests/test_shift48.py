"""Check the XMC paired comparison, conditional sampling and live estimators."""

import json
import subprocess
import sys
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import shift48_external as external
import shift48_method as rule
import shift48_report as report
from shift48_report import read

try:
    import numpy as np

    import shift48_mixture as replay
    import strata48_study as study
    from shift48_mixture import matched
    from shift48_study import Shift
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Live(unittest.TestCase):
    def test_cli(self):
        def run(*args, stdin=None):
            return subprocess.run(
                [sys.executable, '-BS', 'src/shift48.py', '--format', 'json', *args],
                input=stdin,
                capture_output=True,
                check=False,
                cwd=ROOT,
                text=True,
            )

        args = ['--input', 'examples/center48.json', '--total', '143', '--target-rmse', '0.5', '--stop', '24']
        self.assertEqual(run(*args, '--scope', 'external').returncode, 2)
        self.assertEqual(
            run(*args, '--scope', 'xmc', '--source', 'XMC2016', '--estimator', 'partial').returncode, 2
        )
        inventory = args.copy()
        inventory[1] = 'examples/strata48.json'
        self.assertEqual(run(*inventory, '--scope', 'external', '--estimator', 'mix').returncode, 2)
        for method in external.CHOICES:
            out = run(*args, '--scope', 'external', '--estimator', method)
            self.assertEqual(out.returncode, 0, out.stderr)
            (row,) = json.loads(out.stdout)
            self.assertEqual(row['method'], method)
            self.assertFalse(row['requires_manufacturer'])
            self.assertAlmostEqual(row['conditional_center_pct'], (row['lower_pct'] + row['upper_pct']) / 2)
        out = run(*args, '--scope', 'xmc', '--source', 'XMC2016')
        (row,) = json.loads(out.stdout)
        self.assertLessEqual(abs(row['increment_pp']), 0.075 * row['width_pp'] + 1e-12)
        self.assertEqual(run('--view', 'summary', '--group', 'unknown').returncode, 2)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_live_vs_batch(self):
        study.prev.verify()
        for p in rule.PANELS:
            (source,) = [q for q in rule.PANELS if q != p]
            for w in ('block_01', 'block_02', 'block_11'):
                with np.load(study.boot.DATA / (p.lower() + '.npz')) as df:
                    counts = df['counts'][:, df['windows'].tolist().index(w)].astype(float)
                pairs = 100 * counts / study.boot.metadata(p)['bits']
                ids, cols = study.draw(p, 2183, 3)
                f, x, v, stops = study.assignments(p, w, ids, cols)
                for t, ns in stops.items():
                    k, n = int(ns[0]), rule.PREFIX[t]
                    prefix = [
                        {
                            'pairs_pct': pairs[ids[0, i]].tolist(),
                            'mismatches': 0,
                            'triple': [h + 1 for h in study.boot.TRIPLES[cols[0, i]]],
                        }
                        for i in range(n)
                    ]
                    data = {'prefix': prefix, 'continuation_pct': x[0, n:k].tolist()}
                    scores = dict(study.scores(p, w, f, ids[:1], x[:1], v, {t: ns[:1]}, study=Shift))
                    for o in ['none'] if w == 'block_01' else ['none', 'block_07']:
                        r = rule.calculate(data, len(f), t, k, source, o)
                        value = scores[p + '_' + w, t, 'all', 'shift', o, source]
                        self.assertAlmostEqual(value[1], r['verification_pct'] - f.mean())
                        self.assertAlmostEqual(value[3], r['width_pp'])
                        if r['fallback']:
                            self.assertEqual(r['adjustment_pp'], 0)
                    choices = {
                        m: (c[0], mid[0], h[0])
                        for m, c, mid, h in replay.ablation(f[ids[:1, :n]], x[:1, :k], len(f), t, k)
                    }
                    for method in external.CHOICES:
                        r = external.calculate(data, len(f), t, k, method)
                        c, mid, h = choices[method]
                        self.assertAlmostEqual(c, r['verification_pct'])
                        self.assertAlmostEqual(mid, r['conditional_center_pct'])
                        self.assertAlmostEqual(2 * h, r['width_pp'])
                        self.assertEqual(r['union_boards'], max(n, k))
                        self.assertEqual(r['records'], 9 * n + 3 * max(k - n, 0))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_no_labels_or_unobserved_values(self):
        f = np.linspace(0, 12, 360)
        x = np.repeat(f[:, None], 84, axis=1)
        labels = np.repeat(np.arange(3), 120)
        for name in external.FOLLOW:
            for (frame, triples), sizes in matched([(f, x), (f, x)], labels, name):
                self.assertEqual(sizes.sum(), len(frame))
                np.testing.assert_array_equal(frame, triples[:, 0])
        b, c = replay.replay.prev.draw(len(f), 38172, 200)

        def compare(s):
            return [
                (k, m, v)
                for k, m, v in replay.replay.evaluate(f, x, s, b, c, 0.5, extra=replay.ablation)
                if m in external.CHOICES
            ]

        left, right = compare(np.array([360])), compare(np.array([96, 120, 144]))
        self.assertTrue(left)
        for a, b in zip(left, right, strict=True):
            self.assertEqual(a[:2], b[:2])
            np.testing.assert_array_equal(a[2], b[2])

    @unittest.skipIf(np is None, 'NumPy required')
    def test_same_removal_in_both_windows(self):
        f = np.linspace(0, 12, 345)
        for name in external.FOLLOW[3:]:
            ((a, _), _), ((b, _), _) = replay.matched(
                [(f, f[:, None]), (f + 1, f[:, None])], np.zeros(345, int), name
            )
            self.assertEqual(len(a), 325)
            np.testing.assert_array_equal(a + 1, b)
            dropped = np.setdiff1d(f, a)
            if name == 'mixed20':
                self.assertEqual(sum(dropped < 1), 10)
                self.assertEqual(sum((6 <= dropped) & (dropped < 9)), 10)
                continue
            lo, hi = {'low20': (0, 1), 'middle20': (1, 3), 'upper20': (6, 9), 'random20': (0, 13)}[name]
            self.assertTrue(((dropped >= lo) & (dropped < hi)).all())

    def test_point_has_no_total_or_rate_input(self):
        from unittest.mock import patch

        import variance48_external

        data = json.loads((ROOT / 'examples/center48.json').read_text())

        for method in external.CHOICES[1:]:
            ref = external.calculate(data, 143, 0.5, 24, method)
            with patch.object(variance48_external, 'FREQUENCIES', (0, 0, 0)):
                self.assertEqual(ref, external.calculate(data, 143, 0.5, 24, method))
                other = external.calculate(data, 345, 0.5, 24, method)
            self.assertEqual(ref['verification_pct'], other['verification_pct'])
            self.assertNotEqual(ref['width_pp'], other['width_pp'])

    @unittest.skipIf(np is None, 'NumPy required')
    def test_reserved_after_early_stop(self):
        y = np.array([[2.5] * 24 + [0.01] * 12])
        z = np.ones((1, 24))
        obs, terms = replay.observed(y, z, 0.2, 24)
        np.testing.assert_array_equal(obs, y)
        self.assertAlmostEqual(terms[-1][0], 2 / 3)
        with self.assertRaises(ValueError):
            replay.observed(y, np.zeros((1, 48)), 0.2, 24)
        with self.assertRaises(ValueError):
            replay.observed(y[:, :24], z, 0.2, 24)


class Results(unittest.TestCase):
    def test_variance(self):
        data = {f: read(f) for f in report.SIZES}
        full = read('summary')
        self.assertEqual(full, [r for f, rs in data.items() for r in report.summary(rs, f)])
        self.assertEqual(read('stops'), list(report.stop_summary(data)))
        self.assertEqual(read('diagnosis'), [r for f, rs in data.items() for r in report.decompose(rs, f)])
        self.assertEqual(
            read('historical'),
            [
                r
                for f in ('complete', 'deletion')
                for r in report.decompose(report.prior.read(f), f, report.prior.METHODS)
            ],
        )
        for name in ('diagnosis', 'historical'):
            rows = read(name)
            for r in rows:
                delta = r['increment_variance'] + r['twice_covariance'] + r['bias_square_change']
                self.assertAlmostEqual(delta, r['rmse_pp'] ** 2 - r['previous_rmse'] ** 2)
                self.assertGreaterEqual(r['increment_variance'], -1e-15)
            focus = [
                r for r in rows if r['family'] == 'complete' and report.key(r) in report.groups()['loss8']
            ]
            self.assertEqual(len(focus), 8)
            self.assertTrue(all(r['twice_covariance'] < 0 for r in focus))
            if name == 'historical':
                self.assertTrue(all(max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0 for r in focus))
                self.assertEqual(sum(r['variance_change'] > 0 for r in focus), 5)
            else:
                self.assertTrue(all(r['rmse_gain_pp'] > 0 for r in focus))
                self.assertGreater(sum(r['abs_gain_pp'] for r in focus), 0)
        for r in full:
            if r['sample'] == 'pooled' and r['method'] == 'shift':
                self.assertEqual(r['observed95'], r['cells'])
                self.assertEqual(r['invalid'], 0)
                if r['group'] == 'loss11':
                    self.assertEqual(r['both'], r['cells'])
                if r['family'] == 'complete' and r['group'] == 'loss8':
                    self.assertEqual(r['lower_variance'], 8)
                    self.assertEqual(r['both_worse'], 0)
                if r['family'] == 'complete' and r['group'] in ('loss2015', 'loss2016'):
                    self.assertEqual(r['vs_strata_wins'], 4)
                if r['family'] != 'holdout' and r['group'] in ('total', 'loss8', 'prior94', 'loss11'):
                    (a,) = [
                        v
                        for v in full
                        if (v['sample'], v['family'], v['group'], v['method'])
                        == ('pooled', r['family'], r['group'], 'variance')
                    ]
                    for field in ('abs_bias_pp', 'rmse_pp'):
                        self.assertLess(r[field], a[field])
        for rows in data.values():
            for block in report.by_cell(rows, 'pooled').values():
                self.assertEqual(len({r['width_pp'] for r in block.values()}), 1)
                for r in block.values():
                    self.assertAlmostEqual(r['coverage_pct'], 100 * r['hits'] / r['trials'])
        for r in read('stops'):
            if r['method'] == 'shift':
                self.assertEqual(r['observed95'], 888)
                self.assertGreaterEqual(r['simultaneous_min'], 95)

    def test_gaps_and_budget(self):
        s = list(report.old.sensitivity(read('complete') + read('deletion'), read('training'), report.ALL))
        self.assertEqual(s, read('sensitivity'))
        self.assertEqual(list(report.old.gaps(s, report.ALL)), read('gaps'))
        for p in rule.PANELS:
            _, a, b = [r for r in read('gaps') if r['training'] == p]
            for k in ('gap_bias', 'gap_rmse', 'max_gap_rmse', 'max_eval_rmse'):
                self.assertLess(b[k], a[k])
        cost = read('cost')
        self.assertEqual(list(report.old.budgets(cost)), read('budget'))
        for r in cost:
            self.assertLessEqual(r['peak'], 48)
            if r['method'] == 'shift':
                self.assertIn(dict(r, method='variance'), cost)

    def test_composition_bias(self):
        self.assertEqual(list(report.composition_bias()), read('composition_bias'))
        cases = [r for r in read('composition_bias') if r['change'] == 'thin_low' and r['stop'] != 'all']
        self.assertEqual(len(cases), 24)
        self.assertTrue(all(r['bias_pp'] < 0 for r in cases))
        self.assertAlmostEqual(sum(abs(r['bias_pp']) for r in cases) / 24, 0.29085, places=5)

    def test_mixture(self):
        rows = read('mixture')
        self.assertEqual(len(rows), 7 * 3 * 2 * 4 * 4 * 8)
        self.assertEqual(list(report.mixture_summary(rows)), read('mixture_summary'))
        self.check_paired(rows, 50000, 3000)
        exact = [r for r in rows if r['sample'] == 'pooled' and r['method'] == 'mix' and r['stop'] != 'all']
        self.assertEqual(len(exact), 168)
        self.assertGreaterEqual(min(r['coverage_pct'] for r in exact), 95)
        for r in exact:
            if r['change'] in external.FOLLOW[3:]:
                self.assertEqual(r['total'], 325)
        seeds = read('mixture_proposals')
        self.assertEqual(len({r['seed'] for r in seeds}), 140)
        for r in seeds:
            self.assertGreaterEqual(r['proposals'], r['accepted'])
            self.assertEqual(r['accepted'], 3000)

    def test_followup(self):
        rows = read('followup')
        self.assertEqual(len(rows), 8 * 3 * 2 * 4 * 4 * 9)
        self.assertEqual(list(report.mixture_summary(rows, True)), read('followup_summary'))
        self.check_paired(rows, 50000, 3000, 9)
        seeds = read('mixture_proposals') + read('followup_proposals')
        self.assertEqual(len({r['seed'] for r in seeds}), 300)
        for name in external.FOLLOW:
            pairs = {
                r['method']: r
                for r in read('followup_summary')
                if r['sample'] == 'pooled'
                and r['panel'] == 'both'
                and r['change'] == name
                and r['group'] == 'stops'
            }
            self.assertEqual(pairs['tilt']['cells'], 24)
            if name == 'thin_low':
                for method in ('mix', 'tilt'):
                    for field in ('abs_bias_pp', 'rmse_pp'):
                        self.assertLess(pairs[method][field], pairs['partial'][field])

    def test_clipping_misses(self):
        cases = read('clipping')
        self.assertEqual(len(cases), 4)
        for row in cases:
            self.assertEqual(row['unrestricted_hits'], row['trials'])
            self.assertEqual(row['misses_due_to_max'], row['trials'] - row['hits'])
            self.assertEqual(row['lost_after_removal'], 0)
        self.assertEqual(sum(r['misses_due_to_max'] for r in cases if r['method'] == 'tilt'), 295)

    def test_ablation(self):
        rows = read('ablation')
        self.assertEqual(len(rows), 8 * 3 * 2 * 4 * 4 * 11)
        self.check_paired(rows, 50000, 3000, 11)
        self.assertEqual(read('ablation_summary'), list(report.mixture_summary(rows, free=True)))
        self.assertEqual(read('aggregate'), list(report.aggregate(rows)))
        seeds = [
            r['seed'] for phase in ('mixture', 'followup', 'ablation') for r in read(phase + '_proposals')
        ]
        self.assertEqual(len(set(seeds)), 460)
        for group in ('ordinary', 'stops', 24, 36, 48):
            pairs = {
                r['method']: r for r in read('aggregate') if r['sample'] == 'pooled' and r['group'] == group
            }
            for m in ('mix_free', 'tilt_free'):
                self.assertEqual(pairs[m]['observed95'], pairs[m]['cells'])
                self.assertGreaterEqual(pairs[m]['simultaneous_min'], 95)
                for field in ('abs_bias_pp', 'rmse_pp'):
                    self.assertLess(pairs[m][field], pairs['partial'][field])

    def check_paired(self, rows, ordinary, rare, nmethods=8):
        blocks = defaultdict(dict)
        for r in rows:
            block = (r.get('change'), r['panel'], r['sample'], r['target'], r['stop'])
            blocks[block][r['method']] = r
            multiplier = 2 if r['sample'] == 'pooled' else 1
            counts = [r['stopped' + str(k)] for k in (24, 36, 48)]
            self.assertEqual(sum(counts), ordinary * multiplier)
            self.assertEqual(r['hits'] + r['above'] + r['below'], r['trials'])
            self.assertAlmostEqual(100 * r['hits'] / r['trials'], r['coverage_pct'])
            self.assertLessEqual(r['peak'], 48)
            self.assertEqual(r['invalid'], 0)
            n = rule.PREFIX[r['target']]
            self.assertAlmostEqual(r['records'], 9 * n + 3 * (r['boards'] - n))
            if r['kind'] == 'conditional':
                self.assertEqual(r['trials'], rare * multiplier)
            elif r['stop'] == 'all':
                self.assertEqual(r['trials'], sum(counts))
            else:
                self.assertEqual(r['trials'], r['stopped' + str(r['stop'])])
        for (change, panel, sample, t, k), methods in blocks.items():
            self.assertEqual(len(methods), nmethods)
            if nmethods == 11:
                for m in ('mix_free', 'tilt_free'):
                    self.assertEqual(methods[m]['width_pp'], methods['partial']['width_pp'])
            if nmethods >= 9:
                self.assertEqual(methods['tilt']['width_pp'], methods['partial']['width_pp'])
            self.assertEqual(methods['mix']['width_pp'], methods['partial']['width_pp'])
            for col in ('trials', 'records', 'boards'):
                self.assertEqual(len({r[col] for r in methods.values()}), 1)
            for m, r in methods.items():
                if m.endswith('_stop'):
                    for field in ('hits', 'width_pp'):
                        self.assertEqual(r[field], methods[m[:-5]][field])
                if sample == 'pooled':
                    for key in ('trials', 'hits', 'invalid'):
                        self.assertEqual(
                            r[key], sum(blocks[change, panel, s, t, k][m][key] for s in ('fresh', 'confirm'))
                        )


if __name__ == '__main__':
    unittest.main()
