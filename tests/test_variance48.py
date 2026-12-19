"""Check the XMC paired comparison, conditional sampling and live estimators."""

import json
import subprocess
import sys
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import variance48_external as external
import variance48_method as rule
import variance48_report as report
from variance48_report import read

try:
    import numpy as np

    import strata48_study as study
    import variance48_replay as replay
    from variance48_mixture import frames_after
    from variance48_study import Variance
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Live(unittest.TestCase):
    def test_cli(self):
        def run(*args, stdin=None):
            return subprocess.run(
                [sys.executable, '-BS', 'src/variance48.py', '--format', 'json', *args],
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
        self.assertEqual(run(*inventory, '--scope', 'external', '--estimator', 'shape').returncode, 2)
        for method in external.CHOICES:
            out = run(*args, '--scope', 'external', '--estimator', method)
            self.assertEqual(out.returncode, 0, out.stderr)
            (row,) = json.loads(out.stdout)
            self.assertEqual(row['method'], method)
            self.assertFalse(row['requires_manufacturer'])
            self.assertAlmostEqual(row['conditional_center_pct'], (row['lower_pct'] + row['upper_pct']) / 2)
        out = run(*args, '--scope', 'xmc', '--source', 'XMC2016')
        (row,) = json.loads(out.stdout)
        self.assertLessEqual(abs(row['increment_pp']), 0.1 * row['width_pp'] + 1e-12)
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
                    scores = dict(study.scores(p, w, f, ids[:1], x[:1], v, {t: ns[:1]}, study=Variance))
                    for o in ['none'] if w == 'block_01' else ['none', 'block_07']:
                        r = rule.calculate(data, len(f), t, k, source, o)
                        value = scores[p + '_' + w, t, 'all', 'variance', o, source]
                        self.assertAlmostEqual(value[1], r['verification_pct'] - f.mean())
                        self.assertAlmostEqual(value[3], r['width_pp'])
                        if r['fallback']:
                            self.assertEqual(r['adjustment_pp'], 0)
                    choices = {
                        m: (c[0], mid[0], h[0])
                        for m, c, mid, h in replay.extra(
                            f[ids[:1, :n]], x[:1, :k], len(f), t, k, followup=True
                        )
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
        f = np.arange(120) / 10
        x = np.repeat(f[:, None], 84, axis=1)
        labels = np.repeat(np.arange(3), 40)
        for name in ('original', 'thin_low', 'thin_high'):
            for (frame, triples), sizes in frames_after([(f, x), (f, x)], labels, name):
                self.assertEqual(sizes.sum(), len(frame))
                np.testing.assert_array_equal(frame, triples[:, 0])
        b, c = replay.prior.prev.draw(len(f), 38172, 200)

        def compare(s):
            return [
                (k, m, v)
                for k, m, v in replay.prior.evaluate(
                    f, x, s, b, c, 0.5, extra=lambda *args: replay.extra(*args, followup=True)
                )
                if m in external.CHOICES
            ]

        left, right = compare(np.array([120])), compare(np.array([32, 40, 48]))
        self.assertTrue(left)
        for a, b in zip(left, right, strict=True):
            self.assertEqual(a[:2], b[:2])
            np.testing.assert_array_equal(a[2], b[2])

    def test_removed_control(self):
        def score(low):
            return {
                m: (point, offset, h)
                for m, point, offset, h in external.estimates(
                    4.0, 0.0, 2.0, 0.5, low, 0.5 - low, 0.02, 0.1, 345, 0.4, 24
                )
            }

        before, after = score(0.125), score(0.25)
        self.assertAlmostEqual(after['bands'][0] - before['bands'][0], 0.3)
        self.assertEqual(before['partial'], after['partial'])
        self.assertAlmostEqual(before['partial'][2] - before['bands'][2], 0.27)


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
                for r in report.decompose(report.old.read(f), f, report.old.METHODS)
            ],
        )
        for name in ('diagnosis', 'historical'):
            rows = read(name)
            for r in rows:
                delta = r['increment_variance'] + r['twice_covariance'] + r['bias_square_change']
                self.assertAlmostEqual(delta, r['rmse_pp'] ** 2 - r['previous_rmse'] ** 2)
                self.assertGreaterEqual(r['increment_variance'], -1e-15)
            focus = [
                r for r in rows if r['family'] == 'complete' and report.key(r) in report.groups()['loss11']
            ]
            self.assertEqual(len(focus), 11)
            self.assertTrue(all((r['twice_covariance'] > 0) == (name == 'historical') for r in focus))
        for r in full:
            if r['sample'] == 'pooled' and r['method'] == 'variance':
                self.assertEqual(r['observed95'], r['cells'])
                self.assertEqual(r['invalid'], 0)
                if r['group'] == 'loss11':
                    self.assertEqual(r['lower_variance'], r['cells'])
                    self.assertEqual(r['both'], r['cells'])
                if r['family'] == 'complete' and r['group'] in ('loss2015', 'loss2016'):
                    self.assertEqual(r['both'], 4)
        for rows in data.values():
            for block in report.by_cell(rows, 'pooled').values():
                self.assertEqual(len({r['width_pp'] for r in block.values()}), 1)
                for r in block.values():
                    self.assertAlmostEqual(r['coverage_pct'], 100 * r['hits'] / r['trials'])
        for r in read('stops'):
            if r['method'] == 'variance':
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
            if r['method'] == 'variance':
                self.assertIn(dict(r, method='strata'), cost)

    def test_external(self):
        rows = read('external')
        self.assertEqual(len(rows), 864)
        self.assertEqual(list(report.old.external_summary(rows, report.EXTERNAL)), read('external_summary'))
        self.check_paired(rows, 100000, 6000)
        for m in ('bands', 'shape'):
            part = [r for r in rows if r['sample'] == 'pooled' and r['method'] == m and r['stop'] != 'all']
            self.assertEqual(len(part), 24)
            self.assertGreaterEqual(min(r['coverage_pct'] for r in part), 95)
            stress = [r for r in read('stress') if r['method'] == m and r['change'] == 'thin_low']
            self.assertEqual(len(stress), 8)
            self.assertLess(max(r['coverage_pct'] for r in stress), 95)

    def test_mixture(self):
        rows = read('mixture')
        self.assertEqual(len(rows), 3168)
        self.assertEqual(list(report.mixture_summary(rows)), read('mixture_summary'))
        self.check_paired(rows, 50000, 3000)
        summary = read('mixture_summary')
        for name, n, below, high in [
            ('original', 345, 171, 9),
            ('thin_low', 305, 131, 9),
            ('thin_high', 341, 171, 5),
        ]:
            part = [
                r
                for r in rows
                if r['change'] == name and r['sample'] == 'pooled' and r['method'] == 'partial'
            ]
            self.assertEqual({r['total'] for r in part}, {n})
            exact = [r for r in part if r['stop'] != 'all']
            self.assertEqual(len(exact), 24)
            self.assertGreaterEqual(min(r['simultaneous_low_pct'] for r in exact), 95)
            expected = 3.45 * (below / n - 171 / 345) - 5.5 * (high / n - 9 / 345)
            for r in part:
                if r['stop'] == 'all':
                    self.assertAlmostEqual(r['bias_pp'], expected, delta=0.005)
        for g in ('ordinary', 'stops', 24, 36, 48):
            methods = {
                r['method']: r
                for r in summary
                if r['sample'] == 'pooled'
                and r['change'] == 'original'
                and r['panel'] == 'both'
                and r['group'] == g
            }
            for m in ('blocks', 'adaptive'):
                for field in ('abs_bias_pp', 'rmse_pp', 'width_pp'):
                    self.assertLess(methods['partial'][field], methods[m][field])
        seeds = read('external_proposals') + read('mixture_proposals')
        self.assertEqual(len({r['seed'] for r in seeds}), 80)
        for r in seeds:
            self.assertGreaterEqual(r['proposals'], r['accepted'])

    def check_paired(self, rows, ordinary, rare):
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
            self.assertEqual(len(methods), 11 if change else 9)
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
