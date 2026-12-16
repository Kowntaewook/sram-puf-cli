"""CLI, policy isolation and score accounting. No third-party imports."""
import csv
import json
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
import boot
import correction as c


class CorrectionStudy(unittest.TestCase):
    def cli(self, *args, data=None, code=0):
        run = subprocess.run([sys.executable, '-S', str(ROOT/'puf.py'), 'correct', *args],
                             input=data, capture_output=True, text=True)
        self.assertEqual(run.returncode, code, run.stderr)
        self.assertNotIn('Traceback', run.stderr)
        return run.stdout

    def test_decision_inputs_and_formats(self):
        for case, ref, reason in [('xmc2016', 101, 'apply'), ('stm32', 9, 'iqr_range')]:
            name = ROOT/'examples'/f'{case}_scores.json'
            r, = json.loads(self.cli('--scores', str(name), '--reference', str(ref), '--format', 'json'))
            self.assertEqual(r['reason'], reason)
            self.assertEqual(r['boards'] + r['unused'], 48)
            self.assertAlmostEqual(r['raw_pct']-r['estimate_pct'],
                                   r['proposed_shift_pp'] if r['applied'] else 0)
            txt = self.cli('--scores', '-', '--reference', str(ref), data=name.read_text())
            self.assertIn(c.LABELS[reason], txt)
        report = self.cli('--trials', '150', '--format', 'csv')
        rows = list(csv.DictReader(report.splitlines()))
        self.assertEqual([(r['chip'],r['reference']) for r in rows],
                         [('XMC2016','101'),('XMC2016','9'),('STM32','9')])

    def test_invalid_arguments(self):
        for args in [('--chip','STM32','--reference','101'), ('--trials','0'),
                     ('--chip','XMC2015'), ('--target-rmse','0.7'), ('--scores','-','--seed','1')]:
            self.cli(*args, code=2)
        for data in [[], [0,100]*12, [True]*24, [float('nan')]*24, ['4']*24, [101]*24]:
            self.cli('--scores', '-', data=json.dumps(data), code=2)

    def test_stop_and_invariance(self):
        def stream():
            yield from [3, 5]*12
            self.fail('consumed next board after stopping')
        x = c.observe(stream(), .4)
        self.assertEqual(x.boards, 24)
        self.assertAlmostEqual(x.iqr, 2)
        self.assertEqual(c.observe([0, 100]*24, .4).boards, 48)
        self.assertEqual(c.observe([2, 6]*24, .4).boards, 36)
        values = json.loads((ROOT/'examples/xmc2016_scores.json').read_text())
        a = c.individual(values, 101, .4)
        b = c.individual([x+1 for x in values], 101, .4)
        self.assertEqual(a['reason'], b['reason'])
        self.assertAlmostEqual(a['estimate_pct']+1, b['estimate_pct'])
        self.assertEqual(a, c.individual(values[:24] + [100]*24, 101, .4))

    def test_guards(self):
        model = c.model_for(101, .4)
        def reason(se, iqr, mean=4):
            return c.decide(model, c.Observation(24, mean, se, iqr))[1]
        self.assertEqual(reason(0, 0), 'se_range')
        self.assertEqual(reason(.1, .5), 'weak_gain')
        self.assertEqual(reason(.33, .5), 'apply')
        self.assertEqual(reason(.33, 3), 'iqr_range')
        self.assertEqual(reason(.33, .5, .01), 'invalid_estimate')
        self.assertEqual(reason(.33, model['bands'][3]['min_iqr']), 'apply')

    def test_no_scoring_leakage(self):
        for chip, ref, fn in [('XMC2016',101,'metadata'), ('STM32',9,'nine_mean')]:
            owner = boot if fn == 'metadata' else c
            real = getattr(owner, fn)
            def shift(*args):
                v = real(*args)
                if fn == 'metadata':
                    v['all101_pct'] += 1.0
                    return v
                return v+1
            def replay():
                return c.benchmark(chip, ref, .4, 500, 31415)[0]
            before = replay()
            with patch.object(owner, fn, shift):
                after = replay()
            self.assertNotEqual(before['raw_rmse_pp'], after['raw_rmse_pp'])
            for key in ['mean_boards','applied_pct',*(r+'_count' for r in c.LABELS)]:
                self.assertEqual(before[key], after[key])

    def test_matched_losses_and_empty_groups(self):
        for ref in (9,101):
            r, groups = c.benchmark('XMC2016', ref, .4, 500, 121)
            self.assertAlmostEqual(r['gain_mse_pp2'], r['raw_rmse_pp']**2 - r['auto_rmse_pp']**2)
            for kind in ('reason','boards','se_group'):
                group = [g for g in groups if g['group']==kind]
                self.assertEqual(sum(g['trials'] for g in group),500)
                self.assertEqual(sum(g['applied'] for g in group),r['apply_count'])
                for method in ('linear', 'auto'):
                    gain = sum(g['trials']*g[method+'_gain_pp2'] for g in group)/500
                    self.assertAlmostEqual(gain, r['raw_rmse_pp']**2-r[method+'_rmse_pp']**2)
        m = c.model_for(101, .4)
        for se, applied in [(0., False), (.33, True)]:
            with patch.object(c, 'paths', return_value=[c.Observation(24, 4, se, .5)]):
                q, _ = c.evaluate([], 4, m, .4, 1, 3)
                self.assertIsNone(q['conditional_mcse_pp2'])
                self.assertIsNone(q['missed_if_skipped_pct' if applied else 'harm_if_applied_pct'])
                self.assertEqual(q['auto_rmse_pp'],q['linear_rmse_pp' if applied else 'raw_rmse_pp'])

    def test_historical_calibration(self):
        with (ROOT/'results/correction_folds.csv').open(newline='') as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 800)
        for t in c.TARGETS:
            for ref in (101,9):
                model = c.model_for(ref,t)
                for k, band in enumerate(model['bands'], 1):
                    a = [float(r['gain_pp2']) for r in rows if int(r['reference']) == ref
                         and float(r['target_rmse_pp']) == t and int(r['se_group']) == k
                         and int(r['paths']) >= 20]
                    self.assertEqual(band['eligible'], len(a))
                    self.assertEqual(band['enabled'],len(a)>=10 and
                                     sum(v>0 for v in a)*2>len(a) and sum(a)>0)
        ref = c.model_for(101,.4)
        self.assertAlmostEqual(ref['slope'],1.76263547, places=7)
        self.assertAlmostEqual(ref['intercept'],-.35564486, places=7)
        self.assertAlmostEqual(ref['intercept']-c.model_for(9,.4)['intercept'],
                               boot.bias_rows('XMC2015')[0]['no_first_bias_pp'])

    def test_exported_benchmarks(self):
        with (ROOT/'results/correction.csv').open(newline='') as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 12)
        for row in rows:
            self.assertEqual(sum(int(row[k+'_count']) for k in c.LABELS), int(row['trials']))
            self.assertAlmostEqual(float(row['gain_mse_pp2']),
                                   float(row['raw_rmse_pp'])**2-float(row['auto_rmse_pp'])**2)
        cases = [r for r in rows if r['target_rmse_pp'] == '0.4']
        for r in cases:
            q, _ = c.benchmark(r['chip'], int(r['reference']), .4, 500, 83704)
            if r['chip'] == 'STM32':
                self.assertLess(q['applied_pct'], 5)
                self.assertLess(q['auto_rmse_pp'], q['linear_rmse_pp'])
            else:
                self.assertGreater(q['applied_pct'], 50)
                self.assertLess(q['auto_rmse_pp'], q['raw_rmse_pp'])
        self.assertAlmostEqual(float(cases[0]['linear_rmse_pp']), .1741005, places=6)
        self.assertAlmostEqual(float(cases[0]['by_stop_rmse_pp']), .2101965, places=6)
        self.assertAlmostEqual(float(cases[-1]['raw_rmse_pp']), .2917374, places=6)


if __name__ == '__main__':
    unittest.main()
