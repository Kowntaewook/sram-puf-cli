"""Test the post-hoc screen while keeping the original benchmark intact."""
import json
import math
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
import boot
import correction as c
import guard as g
import guard_study as study
import taltech as t


class Guard(unittest.TestCase):
    def cli(self, *args, data=None, code=0):
        run = subprocess.run([sys.executable, '-B', '-S', str(ROOT/'src/guard.py'), *args],
                             text=True, input=data, capture_output=True)
        self.assertEqual(run.returncode, code, run.stderr)
        self.assertNotIn('Traceback', run.stderr)
        return run.stdout

    def test_sign_and_endpoints(self):
        # Squared-error gain is affine in the unknown reference.
        for x in (2, 3, 3.5, 4, 5, 6):
            for d in (-2, -1, -.5, 0, .5, 1, 2):
                better = any((x-d-y)**2 < (x-y)**2 for y in (3,5))
                self.assertEqual(g.screen(x,d,3,5) == 'apply', better)
        self.assertEqual(g.screen(4,2,3,5), 'no_gain_in_range')
        self.assertEqual(g.screen(4,-2,3,5), 'no_gain_in_range')
        self.assertEqual(g.screen(4,0,3,5), 'zero_shift')

    def test_range_source_and_reference(self):
        model9, b9 = g.policy(9, .4)
        model101, b101 = g.policy(101, .4)
        self.assertAlmostEqual(model9['history_pct'], c.nine_mean(boot.load_scores('XMC2015')['no_first']))
        self.assertAlmostEqual(model101['history_pct'], boot.metadata('XMC2015')['all101_pct'])
        for i, (lo, hi, n) in enumerate(g.training_ranges(.4)):
            self.assertEqual(n, 2000)
            self.assertEqual(b9[i], (lo,hi))
            for a, b in zip(b9[i], b101[i]):
                self.assertAlmostEqual(b-a, model101['history_pct']-model9['history_pct'])
        self.assertAlmostEqual(b9[0][0], 3.60343399592, places=10)
        self.assertAlmostEqual(b9[0][1], 4.33462665647, places=10)

    def test_verdict_and_unchanged_prefix(self):
        for name, ref, reason in [('taltech_p6',9,'no_gain_in_range'), ('xmc2016',101,'apply'),
                                  ('stm32',9,'iqr_range')]:
            path = ROOT/'examples'/f'{name}_scores.json'
            values = json.loads(path.read_text())
            row, = json.loads(self.cli('--scores', str(path), '--reference', str(ref), '--format', 'json'))
            base = c.individual(values, ref, .4)
            self.assertEqual(row['reason'], reason)
            self.assertEqual(row['boards'], base['boards'])
            self.assertEqual(row['old_reason'], base['reason'])
            self.assertEqual(row['old_estimate_pct'], base['estimate_pct'])
            self.assertEqual(row['estimate_pct'], base['estimate_pct'] if row['applied'] else base['raw_pct'])
            prefix = values[:row['boards']]
            for fill in [0,100]:
                more = g.individual(prefix + [fill]*(48-len(prefix)), ref, .4)
                self.assertEqual(more, dict(row, unused=48-len(prefix)))

    def test_skip_is_final(self):
        model, ranges = g.policy(9, .4)
        with patch.object(g, 'screen', side_effect=AssertionError('should not be called')):
            self.assertEqual(g.decide(model, ranges, c.Observation(24,4,0,0))[2], 'se_range')

    def test_scoring_is_separate(self):
        name, panel, truth = next(t.load_panels(g.verify()))
        def replay(y):
            return study.evaluate(name, panel, y, 9, .4, 250, 77)[0]
        a, b = replay(truth), replay(truth + 2)
        self.assertNotEqual(a['prevented'], b['prevented'])
        for key in ('auto_count','guard_count','blocked','n24','n36','n48'):
            self.assertEqual(a[key], b[key])
        self.assertIsNone(a['harm_if_applied_pct'])
        one = study.evaluate(name, panel, truth, 9, .4, 1, 42)[0]
        self.assertIsNone(one['conditional_mcse_pp2'])

    def test_cli_errors_and_stdin(self):
        self.cli('--scores', '-', data='[]', code=2)
        self.cli('--reference', '9', code=2)
        for data in ['[', '[]', json.dumps([True]*24), json.dumps([float('nan')]*24),
                     json.dumps([101]*24), json.dumps([0,100]*12)]:
            self.cli('--scores', '-', '--reference', '9', data=data, code=2)
        output = self.cli('--scores', '-', '--reference', '9', data=json.dumps([5]*24))
        self.assertIn('보류', output)

    def test_exported_accounting(self):
        rows = json.loads(self.cli('--all', '--format', 'json'))
        self.assertEqual(len(rows), 32)
        old = {(r.get('chip') or r.get('macro'), int(r['reference']), float(r['target_rmse_pp'])):r
               for f in ('correction.csv', 'taltech.csv') for r in t.read_csv(t.OUT/f)}
        for r in rows:
            study.check_baseline(r, old[r['panel'],r['reference'],r['target_rmse_pp']])
            self.assertEqual(r['trials'], r['n24'] + r['n36'] + r['n48'])
            self.assertEqual(r['auto_count'], r['guard_count'] + r['blocked'])
            self.assertEqual(r['auto_harmed'], r['guard_harmed'] + r['prevented'])
            self.assertEqual(r['blocked'], r['prevented'] + r['missed'] + r['tied'])
            self.assertEqual(r['harm_if_applied_pct'] is None, r['guard_count'] == 0)
            self.assertAlmostEqual(r['auto_minus_guard_mse_pp2'],
                                   r['auto_rmse_pp']**2 - r['guard_rmse_pp']**2, places=12)
        p6, = [r for r in rows if r['panel'] == 'SRAM_1024x32_m16' and r['target_rmse_pp'] == .4]
        self.assertEqual((p6['blocked'], p6['prevented'], p6['missed']), (46958,46958,0))
        self.assertEqual(p6['guard_rmse_pp'], p6['raw_rmse_pp'])
        self.assertEqual(p6['guard_exceed_pct'], 0)
        self.assertTrue(math.isclose(p6['conditional_mcse_pp2'], .00022204866230726245))

    def test_diagnostic_partition(self):
        rows = t.read_csv(t.OUT/'guard_diagnostics.csv')
        for r in rows:
            self.assertEqual(int(r['auto_harmed']), sum(int(r[k]) for k in
                             ('wrong_direction', 'overshoot', 'exact_before')))
        p6, = [r for r in rows if r['panel'] == 'SRAM_1024x32_m16' and r['se_group'] == 'all']
        self.assertEqual([int(p6[k]) for k in ('wrong_direction','overshoot')], [23823,23135])

    def test_location_shift_counterexample(self):
        name, panel, truth = next(t.load_panels(g.verify()))
        moved = [[s-2 for s in board] for board in panel]
        a, b = [study.evaluate(name, p, y, 9, .4, 1000, 20261216)[0]
                for p, y in [(panel,truth), (moved,truth-2)]]
        for key in ('auto_rmse_pp', 'raw_rmse_pp'):
            self.assertAlmostEqual(a[key], b[key], places=12)
        self.assertEqual(a['guard_count'], 0)
        self.assertEqual(b['blocked'], 0)
        self.assertEqual(b['guard_harmed'], a['prevented'])

    def test_common_support_uses_p6_weights(self):
        a = [(.1,.4,1,3)]*60 + [(.2,.4,5,7)]*20
        b = [(.1,.4,2,3)]*20 + [(.2,.4,6,7)]*60
        a.extend([(.3,.4,100,100)]*19)
        b.extend([(.3,.4,100,100)]*20)
        r = study.matched_errors(a, b, .01, .1)
        self.assertEqual((r['cells'], r['xmc_matched'], r['p6_matched']), (2,80,80))
        self.assertEqual((r['xmc_error_pp'], r['p6_error_pp']), (4,5))
        self.assertEqual((r['xmc_subtracted_pp'], r['p6_subtracted_pp']), (6,6))
        self.assertIsNone(study.matched_errors(a, [], .01, .1)['xmc_error_pp'])

    def test_replay_against_export(self):
        name, panel, truth = next(t.load_panels(g.verify()))
        actual, other, diag = study.evaluate(name, panel, truth, 9, .4, 50000, 20261216, True)
        for path, rows in [('guard.csv', [actual]), ('guard_alternatives.csv', other),
                           ('guard_diagnostics.csv', diag)]:
            saved = [r for r in t.read_csv(t.OUT/path)
                     if r['panel'] == name and r['target_rmse_pp'] == '0.4']
            self.assertEqual(len(saved), len(rows))
            for row, expected in zip(rows, saved):
                for k, v in row.items():
                    if isinstance(v, float):
                        self.assertAlmostEqual(v, float(expected[k]), places=10)
                    else:
                        self.assertEqual('' if v is None else str(v), expected[k])


if __name__ == '__main__':
    unittest.main()
