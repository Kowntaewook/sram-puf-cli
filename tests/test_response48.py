"""Check the XMC paired comparison, conditional sampling and live estimators."""

import json
import subprocess
import sys
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import response48_external as external
import response48_method as rule
import response48_report as report
from response48_report import read

try:
    import numpy as np

    import response48_mixture as replay
    import strata48_replay as legacy
    import strata48_study as study
    from response48_mixture import matched
    from response48_study import Response
except ModuleNotFoundError as exc:
    if exc.name not in ('numpy', 'scipy'):
        raise
    np = None


class Live(unittest.TestCase):
    def test_cli(self):
        def run(*args, stdin=None):
            return subprocess.run(
                [sys.executable, '-BS', 'src/response48.py', '--format', 'json', *args],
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
        self.assertEqual(run(*inventory, '--scope', 'external', '--estimator', 'response').returncode, 2)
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
        for group, n in [('loss19', 19), ('prior111', 111)]:
            out = run('--view', 'external_diagnosis', '--group', group)
            self.assertEqual(len(json.loads(out.stdout)), n)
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
                    scores = dict(study.scores(p, w, f, ids[:1], x[:1], v, {t: ns[:1]}, study=Response))
                    for o in ['none'] if w == 'block_01' else ['none', 'block_07']:
                        r = rule.calculate(data, len(f), t, k, source, o)
                        value = scores[p + '_' + w, t, 'all', 'response', o, source]
                        self.assertAlmostEqual(value[1], r['verification_pct'] - f.mean())
                        self.assertAlmostEqual(value[3], r['width_pp'])
                        if r['fallback']:
                            self.assertEqual(r['adjustment_pp'], 0)
                    choices = {
                        m: (c[0], mid[0], h[0])
                        for m, c, mid, h in replay.followup(f[ids[:1, :n]], x[:1, :k], len(f), t, k)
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
        for name in (*external.CHANGES, *external.NEW):
            for (frame, triples), sizes in matched([(f, x), (f, x)], labels, name):
                self.assertEqual(sizes.sum(), len(frame))
                np.testing.assert_array_equal(frame, triples[:, 0])
        b, c = replay.prev.draw(len(f), 38172, 200)

        def compare(s):
            return [
                (k, m, v)
                for k, m, v in legacy.evaluate(f, x, s, b, c, 0.5, extra=replay.followup)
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
        for name in (*external.CHANGES[3:], *external.NEW):
            ((a, _), _), ((b, _), _) = replay.matched(
                [(f, f[:, None]), (f + 1, f[:, None])], np.zeros(345, int), name
            )
            self.assertEqual(len(a), 325)
            np.testing.assert_array_equal(a + 1, b)
            dropped = np.setdiff1d(f, a)
            if name in ('mixed20', *external.HELD, *external.NEW):
                counts = (
                    sum(dropped < 1),
                    sum((1 <= dropped) & (dropped < 3)),
                    sum((6 <= dropped) & (dropped < 9)),
                )
                self.assertEqual(
                    counts,
                    {
                        'mixed20': (10, 0, 10),
                        'low15_upper5': (15, 0, 5),
                        'low5_upper15': (5, 0, 15),
                        'middle10_upper10': (0, 10, 10),
                        'low10_middle10': (10, 10, 0),
                        'middle15_upper5': (0, 15, 5),
                    }[name],
                )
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
        obs, terms = replay.previous.observed(y, z, 0.2, 24)
        np.testing.assert_array_equal(obs, y)
        self.assertAlmostEqual(terms[-1][0], 2 / 3)
        with self.assertRaises(ValueError):
            replay.previous.observed(y, np.zeros((1, 48)), 0.2, 24)
        with self.assertRaises(ValueError):
            replay.previous.observed(y[:, :24], z, 0.2, 24)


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
                r for r in rows if r['family'] == 'complete' and report.key(r) in report.groups()['loss2']
            ]
            self.assertEqual(len(focus), 2)
            if name == 'historical':
                self.assertTrue(all(max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0 for r in focus))
                self.assertEqual(sum(r['variance_change'] > 0 for r in focus), 1)
                self.assertTrue(all(r['bias_square_change'] > 0 and r['twice_covariance'] < 0 for r in focus))
            else:
                self.assertTrue(all(min(r['abs_gain_pp'], r['rmse_gain_pp']) > 0 for r in focus))
        for r in full:
            if r['sample'] == 'pooled' and r['method'] == 'response':
                self.assertEqual(r['observed95'], r['cells'])
                self.assertEqual(r['invalid'], 0)
                if r['family'] == 'complete' and r['group'] in (
                    'loss2',
                    'prior104',
                    'loss8',
                    'loss11',
                    'loss2015',
                    'loss2016',
                ):
                    self.assertEqual(r['both_worse'], 0)
                if r['family'] == 'complete' and r['group'] == 'total':
                    self.assertEqual((r['both'], r['both_worse']), (95, 3))
                if (r['family'] != 'holdout' and r['group'] == 'total') or (
                    r['family'] == 'complete' and r['group'] in ('loss2', 'prior104', 'loss8', 'loss11')
                ):
                    (a,) = [
                        v
                        for v in full
                        if (v['sample'], v['family'], v['group'], v['method'])
                        == ('pooled', r['family'], r['group'], 'shift')
                    ]
                    for field in ('abs_bias_pp', 'rmse_pp'):
                        self.assertLess(r[field], a[field])
        for rows in data.values():
            for block in report.by_cell(rows, 'pooled').values():
                self.assertEqual(len({r['width_pp'] for r in block.values()}), 1)
                for r in block.values():
                    self.assertAlmostEqual(r['coverage_pct'], 100 * r['hits'] / r['trials'])
        for r in read('stops'):
            if r['method'] == 'response':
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
            if r['method'] == 'response':
                self.assertIn(dict(r, method='shift'), cost)

    def test_historical_cells(self):
        rows = read('external_history')
        self.assertEqual(rows, list(report.diagnose(report.prior.read('ablation'), 'partial', 'tilt_free')))
        loss = [r for r in rows if max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0 and r['stop'] != 'all']
        self.assertEqual(len(loss), 19)
        self.assertTrue(all(r['group'] == 'loss19' and r['target'] <= 0.3 for r in loss))
        self.assertEqual(sum(r['bias_pp'] > 0 for r in loss), 17)
        self.assertEqual([sum(r['stop'] == k for r in loss) for k in (24, 36, 48)], [8, 11, 0])
        self.assertEqual(sum(r['group'] == 'prior111' for r in rows), 111)
        for r in rows:
            self.assertAlmostEqual(
                r['bias_square_change'] + r['variance_change'], r['rmse_pp'] ** 2 - r['previous_rmse'] ** 2
            )
        upper = [r for r in rows if r['change'] == 'upper20' and r['stop'] != 'all']
        self.assertEqual(len(upper), 24)
        self.assertTrue(all(r['bias_pp'] > 0 for r in upper))
        self.assertAlmostEqual(
            100 * (sum(abs(r['bias_pp']) for r in upper) / sum(abs(r['previous_bias']) for r in upper) - 1),
            11.31,
            places=2,
        )

    def check_external(self, stable):
        file = 'stable' if stable else 'external'
        method = 'stable' if stable else 'response'
        groups = 13 if stable else 11
        nmethods = 11 if stable else 9
        rows = read(file)
        self.assertEqual(len(rows), groups * 3 * 2 * 4 * 4 * nmethods)
        self.check_paired(rows, 50000, 3000, nmethods)
        self.assertEqual(read(file + '_summary'), list(report.external_summary(rows, stable)))
        self.assertEqual(read(file + '_diagnosis'), list(report.diagnose(rows, 'tilt_free', method)))
        pairs = list(report.aggregate(rows, stable))
        self.assertEqual(read('stable_aggregate' if stable else 'aggregate'), pairs)
        exact = [r for r in rows if r['sample'] == 'pooled' and r['method'] == method and r['stop'] != 'all']
        self.assertEqual(len(exact), groups * 24)
        self.assertGreaterEqual(min(r['coverage_pct'] for r in exact), 95)
        for r in exact:
            if r['change'] in (*external.CHANGES[3:], *external.NEW):
                self.assertEqual(r['total'], 325)
        for k in (24, 36, 48):
            self.assertEqual(sum(r['stop'] == k for r in exact), groups * 8)
        seeds = read(file + '_proposals')
        self.assertEqual(len({r['seed'] for r in seeds}), groups * 20)
        for r in seeds:
            self.assertGreaterEqual(r['proposals'], r['accepted'])
            self.assertEqual(r['accepted'], 3000)
        for group in ('ordinary', 'stops', 'loss19', 24, 36, 48):
            stats = {
                r['method']: r
                for r in pairs
                if r['sample'] == 'pooled' and r['group'] == group and r['cohort'] == 'known'
            }
            for field in ('abs_bias_pp', 'rmse_pp'):
                self.assertLess(stats[method][field], stats['tilt_free'][field])
            if group == 'loss19':
                self.assertEqual(stats[method]['cells'], 19)
                self.assertEqual(stats[method]['both'], 19)
                self.assertEqual(stats[method]['vs_partial_losses'], 15 if stable else 8)
        for r in pairs:
            if r['method'] == method and r['group'] == 'loss19':
                self.assertEqual(r['both'], 19)
        self.assertGreaterEqual(min(r['simultaneous_low_pct'] for r in exact), 95)

    def test_external(self):
        self.check_external(False)

    def test_stable(self):
        self.check_external(True)
        rows = read('stable_summary')
        for name in ('thin_low', 'upper20'):
            stats = {
                r['method']: r
                for r in rows
                if r['sample'] == 'pooled'
                and r['group'] == 'stops'
                and r['panel'] == 'both'
                and r['change'] == name
            }
            for field in ('abs_bias_pp', 'rmse_pp'):
                self.assertLess(stats['stable'][field], stats['tilt_free'][field])
                self.assertLess(stats['stable'][field], stats['partial'][field])
        for cohort, group, n in [
            ('known', 'prior111', 111),
            ('known', 'stops', 192),
            ('held', 'stops', 72),
            ('new', 'stops', 48),
        ]:
            stats = {
                r['method']: r
                for r in read('stable_aggregate')
                if r['cohort'] == cohort and r['group'] == group and r['sample'] == 'pooled'
            }
            self.assertEqual(stats['stable']['cells'], n)
            self.assertLess(stats['stable']['abs_bias_pp'], stats['tilt_free']['abs_bias_pp'])
            if cohort == 'held':
                self.assertGreater(stats['stable']['rmse_pp'], stats['tilt_free']['rmse_pp'])
            else:
                self.assertLess(stats['stable']['rmse_pp'], stats['tilt_free']['rmse_pp'])
        self.assertTrue(
            {r['seed'] for r in read('stable_proposals')}.isdisjoint(
                r['seed'] for r in read('external_proposals')
            )
        )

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
            for m in ('tilt_free', 'constant', 'response'):
                self.assertEqual(methods[m]['width_pp'], methods['partial']['width_pp'])
            if 'stable' in methods:
                self.assertEqual(methods['stable']['width_pp'], methods['tilt_free']['width_pp'])
                if k != 'all':
                    base = 'response' if t <= 0.3 and k < 48 else 'tilt_free'
                    self.assertEqual(methods['early_only'], dict(methods[base], method='early_only'))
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
