"""Invariants of the consecutive-start and unordered-board experiments."""
import json
from pathlib import Path
import subprocess
import sys
import unittest
from statistics import fmean
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))

import balance48_method as rule
import balance48_report as report
import interval_method as ci

try:
    import numpy as np
    import balance48_rare as rare
    import balance48_uno as uno
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


def pooled(name, method):
    return [r for r in report.read(name) if r['sample'] == 'pooled' and r['method'] == method]


def call(*args):
    return subprocess.run([sys.executable, '-BS', 'src/balance48.py', *args, '--format', 'json'],
                          cwd=ROOT, text=True, capture_output=True)


class Comparison(unittest.TestCase):
    def test_pooled_wilson_and_pairing(self):
        for name in ('ordinary', 'rare', 'uno'):
            groups = {}
            for r in report.read(name):
                key = tuple(r.get(k) for k in ('panel', 'target', 'stop'))
                groups.setdefault(key, {}).setdefault(r['method'], {})[r['sample']] = r
                for k, v in ci.coverage(r['hits'], r['trials']).items():
                    self.assertEqual(r[k], v)
                self.assertLessEqual(r['hits']+r['invalid'], r['trials'])
            for methods in groups.values():
                ref = methods['blind' if name == 'uno' else 'nearby']['pooled']
                for runs in methods.values():
                    a, b, total = (runs[k] for k in ('fresh', 'confirm', 'pooled'))
                    self.assertEqual(total['hits']-ref['hits'], total['gained']-total['lost'])
                    for k in ('trials', 'hits', 'gained', 'lost', 'invalid'):
                        self.assertEqual(total[k], a[k]+b[k])
                    for k in ('width_pp', 'bias_pp', 'rmse_pp'):
                        d = 2 if k == 'rmse_pp' else 1
                        self.assertAlmostEqual(total[k]**d,
                            sum(r[k]**d*r['trials'] for r in (a, b))/total['trials'])

    def test_primary_denominators_and_costs(self):
        self.assertEqual(list(report.primary()), report.read('xmc'))
        for method, old, new in [('nearby', 57, 57), ('balanced', 68, 72)]:
            ordinary = pooled('ordinary', method)
            primary = pooled('xmc', method)
            self.assertEqual(len(primary), 120)
            self.assertEqual(sum(r['near'] for r in ordinary), 48+old)
            self.assertEqual(sum(r['near'] for r in primary), 48+new)
            self.assertEqual(sum(r['source']=='conditional' for r in primary), 6)
            for r in primary:
                if r['target'] == .5 and r['stop'] == 48:
                    self.assertEqual((r['source'], r['trials']), ('conditional', 180000))
                else:
                    self.assertEqual(r['source'], 'ordinary')
            for r in ordinary:
                if r['stop'] != 'all':
                    continue
                group = {a['stop']: a for a in ordinary if a['panel'] == r['panel']
                         and a['target'] == r['target']}
                self.assertEqual(r['trials'], 2400000)
                for k in ('trials', 'hits'):
                    self.assertEqual(group['early'][k], group[24][k]+group[36][k])
                    self.assertEqual(r[k], group['early'][k]+group[48][k])
        bills = report.read('cost')
        self.assertEqual(len(bills), 12*24*3)
        for r in bills:
            self.assertLessEqual(r['peak'], 48)
            if r['method'] == 'balanced':
                self.assertIn(dict(r, method='nearby'), bills)
        self.assertEqual(list(report.costs()), report.read('budget'))

    def test_changes_and_tradeoffs(self):
        x, u = report.read('xmc'), report.read('uno')
        self.assertEqual(list(report.summary(x, u)), report.read('summary'))
        changes = list(report.changes(x, u))
        self.assertEqual(changes, report.read('changes'))
        self.assertEqual(len(changes), 21)
        self.assertTrue(all(r['near'] for r in changes))
        self.assertEqual(sum(r['baseline_near'] for r in changes), 3)
        self.assertEqual({r['panel'] for r in changes if r['method']=='complete'},
                         {'OneBoard3', 'OneBoard4', 'OneBoard5', 'OneBoard9'})
        for name, base, method in [('xmc', 'nearby', 'balanced'), ('uno', 'blind', 'complete')]:
            prev, new = pooled(name, base), pooled(name, method)
            self.assertTrue(all(r['near'] and not r['invalid'] for r in new))
            for a, b in zip(prev, new, strict=True):
                for k in ('panel', 'target', 'stop', 'trials'):
                    self.assertEqual(a.get(k), b.get(k))
                for k in ('width_pp', 'rmse_pp'):
                    self.assertLess(b[k], a[k])
            if name == 'xmc':
                self.assertEqual(sum(abs(b['bias_pp']) > abs(a['bias_pp'])
                                     for a, b in zip(prev, new) if a['stop']=='all'), 20)

    def test_census_and_blind(self):
        full = [r for r in report.read('exact') if r['group']=='all']
        self.assertEqual(len(full), 14)
        self.assertTrue(all((r['sets'], r['hits'], r['invalid']) == (252, 240, 0) for r in full))
        self.assertTrue(all((r['peak'], r['records'], r['full_pairs']) == (5, 45, 180)
                            for r in pooled('uno', 'complete')))
        for r in pooled('uno', 'blind'):
            flags = [a for a in report.read('flags') if a['panel']==r['panel'] and a['sample']=='pooled']
            self.assertEqual(sum(a['trials'] for a in flags), r['trials'])
            self.assertAlmostEqual(sum(a['trials']*a['coverage_pct'] for a in flags)/r['trials'],
                                   r['coverage_pct'])
        self.assertEqual([r['hits'] for r in report.read('rounding') if r['panel']=='Grid3'],
                         [240, 240, 241, 237])

    def test_calculators_and_filters_without_numpy(self):
        rows = json.loads(call('--view', 'changes').stdout)
        self.assertEqual(len(rows), 21)
        boards = json.loads(call('--method', 'complete', '--schedule', '--seed', '42').stdout)
        self.assertEqual(len({r['slot'] for r in boards}), 5)
        self.assertEqual(sum(len(r['positions']) for r in boards), 45)
        x = ['--method', 'balanced', '--target-rmse', '.5', '--total', '143']
        plan = json.loads(call(*x, '--schedule', '--seed', '4', '--addresses', '512').stdout)
        self.assertEqual(len(plan), 24*160)
        obs = json.loads(call(*x, '--stop', '48', '--input', 'examples/balance48_prefix.json').stdout)
        self.assertEqual(obs[0]['union_boards'], 48)
        self.assertEqual(call(*x, '--stop', 'early', '--input', 'examples/balance48_prefix.json').returncode, 2)
        self.assertEqual(call('--method', 'complete', '--input', 'examples/balance48_complete.json').returncode, 0)

    def test_order_and_invalid_data(self):
        data = json.loads((ROOT/'examples/balance48_complete.json').read_text())
        data[0][3] = 42
        self.assertEqual(rule.complete(data), rule.complete([row[::-1] for row in data[::-1]]))
        data[1][0] = 31
        with self.assertRaises(ValueError):
            rule.complete(data)
        prefix = [dict(mean_pct=3.2, mismatches=161)]*24
        with self.assertRaises(ValueError):
            rule.interval(prefix, 143, .5, 48)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_replay_matches_cli_and_rejection_check(self):
        study = rare.study
        study.verify()
        p = 'XMC2016'
        boards, cols = study.budget.draw(p, 917, 100)
        frame, stops = study.study.disjoint(p, 'block_04', boards, cols)
        for t, ns in stops.items():
            vector = study.intervals(frame, boards, 917, t, ns)['balanced']
            n = rule.base.prefix(len(frame), t)
            y = frame[boards[:, :n]]
            counts = np.random.default_rng([917, len(frame), n, 915]).binomial(160, y/100)
            for j in (0, 5, 99):
                data = [dict(mean_pct=float(v), mismatches=int(x)) for v, x in zip(y[j], counts[j])]
                value = rule.interval(data, len(frame), t, int(ns[j]))
                self.assertAlmostEqual(value['verification_pct'], frame.mean()+vector[0, j])
                self.assertAlmostEqual(value['width_pp'], 2*vector[1, j])
        with TemporaryDirectory() as tmp:
            rows, totals = rare.replay(rare.build(tmp), p, 'fresh', 50)
        self.assertEqual(len(rows), 12)
        self.assertTrue(all(a['proposed'] >= a['retained'] for a in totals))
        self.assertTrue(all(a['retained']==50 and a['rejected_in_guard']==0 for a in totals))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_census_is_invariant_to_record_permutations(self):
        grid = np.arange(360).reshape(10, 36)/20
        grid[0, 0] = 35
        first, flags = uno.census(grid)
        second, _ = uno.census(grid[:, ::-1])
        self.assertEqual(int(flags.sum()), 126)
        np.testing.assert_allclose(first, second, atol=1e-12)
        self.assertAlmostEqual(fmean(first[2]), 45)
