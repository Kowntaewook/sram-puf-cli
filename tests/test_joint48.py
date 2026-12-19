"""Check the XMC paired comparison, conditional sampling and live estimators."""

import json
import subprocess
import sys
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import joint48_external as external
import joint48_method as rule
import joint48_report as report
from joint48_report import read

try:
    import numpy as np

    import joint48_mixture as replay
    import strata48_replay as legacy
    import strata48_study as study
    from joint48_mixture import matched
    from joint48_study import Joint, Scaled
    from shift48_mixture import observed
except ModuleNotFoundError as exc:
    if exc.name not in ('numpy', 'scipy'):
        raise
    np = None


class Live(unittest.TestCase):
    def test_cli(self):
        def run(*args, stdin=None):
            return subprocess.run(
                [sys.executable, '-BS', 'src/joint48.py', '--format', 'json', *args],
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
        self.assertEqual(run('--scaled', '--view', 'aggregate').returncode, 2)
        out = run(*args, '--scope', 'xmc', '--source', 'XMC2016', '--scaled')
        self.assertAlmostEqual(json.loads(out.stdout)[0]['increment_pp'], 0.4 * row['increment_pp'])
        for group, n in [('loss25', 25), ('loss15', 15), ('loss17', 17), ('loss19', 19), ('prior111', 111)]:
            out = run('--view', 'external_diagnosis', '--reference', 'stable', '--group', group)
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
                    for scaled, plan in ((True, Scaled), (False, Joint)):
                        scores = dict(study.scores(p, w, f, ids[:1], x[:1], v, {t: ns[:1]}, study=plan))
                        for o in ['none'] if w == 'block_01' else ['none', 'block_07']:
                            r = rule.calculate(data, len(f), t, k, source, o, scaled=scaled)
                            value = scores[p + '_' + w, t, 'all', 'joint', o, source]
                            self.assertAlmostEqual(value[1], r['verification_pct'] - f.mean())
                            self.assertAlmostEqual(value[3], r['width_pp'])
                            if r['fallback']:
                                self.assertEqual(r['adjustment_pp'], 0)
                    choices = {
                        m: (c[0], mid[0], h[0])
                        for m, c, mid, h in replay.extra(f[ids[:1, :n]], x[:1, :k], len(f), t, k)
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
        for name in external.CHANGES:
            for (frame, triples), sizes in matched([(f, x), (f, x)], labels, name):
                self.assertEqual(sizes.sum(), len(frame))
                np.testing.assert_array_equal(frame, triples[:, 0])
        b, c = replay.prev.draw(len(f), 38172, 200)

        def compare(s):
            return [
                (k, m, v)
                for k, m, v in legacy.evaluate(f, x, s, b, c, 0.5, extra=replay.extra)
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
        for name in external.CHANGES[3:]:
            ((a, _), _), ((b, _), _) = replay.matched(
                [(f, f[:, None]), (f + 1, f[:, None])], np.zeros(345, int), name
            )
            self.assertEqual(len(a), 325)
            np.testing.assert_array_equal(a + 1, b)
            dropped = np.setdiff1d(f, a)
            if name in ('mixed20', *external.CHANGES[8:]):
                counts = (
                    sum(dropped < 1),
                    sum((1 <= dropped) & (dropped < 3)),
                    sum((6 <= dropped) & (dropped < 9)),
                )
                self.assertEqual(
                    counts,
                    {
                        'low5_middle10_upper5': (5, 10, 5),
                        'low8_middle4_upper8': (8, 4, 8),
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
        obs, terms = observed(y, z, 0.2, 24)
        np.testing.assert_array_equal(obs, y)
        self.assertAlmostEqual(terms[-1][0], 2 / 3)
        with self.assertRaises(ValueError):
            observed(y, np.zeros((1, 48)), 0.2, 24)
        with self.assertRaises(ValueError):
            observed(y[:, :24], z, 0.2, 24)


class Results(unittest.TestCase):
    def test_groups_and_history(self):
        names = report.groups()
        self.assertEqual([len(names[k]) for k in ('loss3', 'prior95', 'loss2')], [3, 95, 2])
        historical = read('historical')
        self.assertEqual(
            historical,
            [
                r
                for f in ('complete', 'deletion')
                for r in report.decompose(report.prior.read(f), f, report.prior.METHODS)
            ],
        )
        focus = [r for r in historical if r['family'] == 'complete' and report.key(r) in names['loss3']]
        self.assertEqual(len(focus), 3)
        for r in focus:
            self.assertLess(r['mse_gain_upper'], 0)
            self.assertLess(r['gain_lower_pp'], 0)
            self.assertGreater(r['gain_upper_pp'], 0)
            self.assertGreater(r['variance_change'], r['bias_square_change'])
        self.assertEqual(read('half'), list(report.half_control(historical)))
        self.assertEqual(sum(max(r['abs_gain_pp'], r['rmse_gain_pp']) < 0 for r in read('half')), 66)
        self.assertEqual(read('scaling'), list(report.scaling(read('diagnosis'))))
        self.assertEqual(
            [r['both_worse'] for r in read('scaling') if r['group'] == 'total'], [0, 0, 1, 2, 4, 6]
        )
        self.assertEqual(len(report.loss6()), 6)

    def xmc(self, scaled):
        data = {f: read(f, scaled) for f in report.SIZES}
        summary = read('summary', scaled)
        self.assertEqual(summary, [r for f, rs in data.items() for r in report.summary(rs, f, scaled)])
        self.assertEqual(read('stops', scaled), list(report.stop_summary(data)))
        self.assertEqual(
            read('diagnosis', scaled), [r for f, rs in data.items() for r in report.decompose(rs, f)]
        )
        for r in read('diagnosis', scaled):
            delta = r['increment_variance'] + r['twice_covariance'] + r['bias_square_change']
            self.assertAlmostEqual(delta, r['rmse_pp'] ** 2 - r['previous_rmse'] ** 2)
        for block in data.values():
            for rows in report.by_cell(block, 'pooled').values():
                self.assertEqual(len({r['width_pp'] for r in rows.values()}), 1)
                for r in rows.values():
                    self.assertAlmostEqual(r['coverage_pct'], 100 * r['hits'] / r['trials'])
                    self.assertEqual(r['invalid'], 0)
        for r in read('stops', scaled):
            if r['method'] == 'joint':
                self.assertEqual(r['observed95'], 888)
                self.assertGreaterEqual(r['simultaneous_min'], 95)
        for group in ('total', 'loss3', 'prior95'):
            bank = {
                r['method']: r
                for r in summary
                if r['family'] == 'complete' and r['sample'] == 'pooled' and r['group'] == group
            }
            for field in ('abs_bias_pp', 'rmse_pp'):
                self.assertLess(bank['joint'][field], bank['response'][field])
            if group == 'loss3':
                self.assertEqual(bank['joint']['both'], 3)
        cost = read('cost', scaled)
        self.assertEqual(read('budget', scaled), list(report.old.budgets(cost)))
        for r in cost:
            self.assertLessEqual(r['peak'], 48)
            if r['method'] == 'joint':
                self.assertIn(dict(r, method='response'), cost)
        refits = list(
            report.old.sensitivity(data['complete'] + data['deletion'], read('training', scaled), report.ALL)
        )
        self.assertEqual(read('sensitivity', scaled), refits)
        self.assertEqual(read('gaps', scaled), list(report.old.gaps(refits, report.ALL)))

    def test_initial(self):
        self.xmc(False)

    def test_scaled(self):
        self.xmc(True)
        for r in read('summary', True):
            if r['method'] == 'joint' and r['family'] == 'complete' and r['group'] == 'total':
                self.assertEqual(r['both_worse'], 0)
        rows = [r for r in read('diagnosis', True) if r['family'] == 'complete']
        for r in rows:
            if report.key(r) in report.groups()['loss3']:
                self.assertGreater(min(r['gain_lower_pp'], r['mse_gain_lower']), 0.0)
        for g in ('loss2', 'loss8', 'loss11', 'loss2015', 'loss2016'):
            cell = [r for r in rows if report.key(r) in report.groups()[g]]
            for field in ('abs_gain_pp', 'rmse_gain_pp'):
                self.assertGreater(sum(r[field] for r in cell), 0)
        self.assertEqual(sum(r['abs_gain_pp'] > 0 and r['rmse_gain_pp'] > 0 for r in rows), 97)

    def test_external_groups(self):
        tags = report.labels()
        self.assertEqual(
            [len(tags[g]) for g in ('loss25', 'loss15', 'loss17', 'loss19', 'prior111', 'prior75')],
            [25, 15, 17, 19, 111, 75],
        )
        self.assertFalse(tags['loss25'] & tags['loss17'])
        self.assertEqual(tags['loss15'], tags['loss17'] & tags['loss19'])
        self.assertEqual(len(tags['loss25'] & tags['prior111']), 21)
        history = read('external_history')
        self.assertEqual(history, list(report.external_history(report.prior.read('stable'))))
        for group, n, neg, ref in [('loss25', 25, 20, 'tilt_free'), ('loss15', 15, 2, 'partial')]:
            subset = [r for r in history if r['group'] == group and r['sample'] == 'pooled']
            self.assertEqual(len(subset), n)
            self.assertEqual(sum(r['bias_pp'] < 0 for r in subset), neg)
            for r in subset:
                self.assertEqual(r['reference'], ref)
                self.assertLess(max(r['abs_gain_pp'], r['rmse_gain_pp']), 0)
                self.assertAlmostEqual(
                    r['variance_change'] + r['bias_square_change'],
                    r['rmse_pp'] ** 2 - r['previous_rmse'] ** 2,
                )

    def test_external(self):
        rows = read('external')
        self.assertEqual(len(rows), 15 * 3 * 2 * 4 * 4 * 11)
        self.check_paired(rows, 50000, 3000)
        self.assertEqual(read('external_summary'), list(report.external_summary(rows)))
        self.assertEqual(read('external_diagnosis'), list(report.external_diagnosis(rows)))
        pairs = list(report.aggregate(rows))
        self.assertEqual(read('aggregate'), pairs)
        stops = [r for r in rows if r['sample'] == 'pooled' and r['stop'] != 'all' and r['method'] == 'joint']
        self.assertEqual([sum(r['stop'] == k for r in stops) for k in (24, 36, 48)], [120] * 3)
        self.assertGreaterEqual(min(r['coverage_pct'] for r in stops), 95)
        self.assertGreaterEqual(min(r['simultaneous_low_pct'] for r in stops), 95)
        seeds = read('external_proposals')
        self.assertEqual(len({r['seed'] for r in seeds}), 300)
        for r in seeds:
            self.assertEqual(r['accepted'], 3000)
            self.assertGreaterEqual(r['proposals'], 3000)
        for cohort, n in [('known', 192), ('held', 72), ('new', 48), ('unseen', 48)]:
            (group,) = [
                r
                for r in pairs
                if r['sample'] == 'pooled'
                and r['group'] == 'stops'
                and r['cohort'] == cohort
                and r['method'] == 'joint'
            ]
            self.assertEqual(group['cells'], n)
        for g in ('loss25', 'loss15', 'stops'):
            stats = {
                r['method']: r
                for r in pairs
                if r['sample'] == 'pooled' and r['group'] == g and r['cohort'] == 'known'
            }
            for field in ('abs_bias_pp', 'rmse_pp'):
                self.assertLess(stats['joint'][field], stats['stable'][field])

    def test_fixed_comparators(self):
        pooled = [r for r in read('aggregate') if r['sample'] == 'pooled' and r['cohort'] == 'known']
        for g, column, before, after in [
            ('loss25', 'vs_tilt_losses', 24, 13),
            ('loss15', 'vs_partial_losses', 14, 11),
            ('stops', 'vs_partial_losses', 18, 14),
        ]:
            block = {r['method']: r for r in pooled if r['group'] == g}
            self.assertEqual((block['stable'][column], block['joint'][column]), (before, after))
        for g in (24, 36, 48, 'ordinary', 'prior111', 'prior75'):
            block = {r['method']: r for r in pooled if r['group'] == g}
            for field in ('abs_bias_pp', 'rmse_pp'):
                self.assertLess(block['joint'][field], block['stable'][field])
        summary = read('external_summary')
        for name in ('thin_low', 'upper20', *external.COHORTS['unseen']):
            block = {
                r['method']: r
                for r in summary
                if r['sample'] == 'pooled'
                and r['change'] == name
                and r['panel'] == 'both'
                and r['group'] == 'stops'
            }
            for field in ('abs_bias_pp', 'rmse_pp'):
                self.assertLess(block['joint'][field], block['stable'][field])

    def check_paired(self, rows, ordinary, rare, nmethods=11):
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
            for m in ('tilt_free', 'response', 'stable', 'simple', 'joint'):
                self.assertEqual(methods[m]['width_pp'], methods['partial']['width_pp'])
            if k != 'all':
                base = 'tilt_free' if t == 0.5 else 'response' if (t, k) == (0.2, 36) else 'stable'
                self.assertEqual(methods['simple'], dict(methods[base], method='simple'))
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
