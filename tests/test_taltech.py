"""Verify the locked external validation using only the committed counts."""
import csv
import math
from pathlib import Path
import statistics
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
import correction
import taltech as t


class TalTech(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lock = t.verify()
        cls.panels = list(t.load_panels(cls.lock))
        cls.results = t.read_csv(t.OUT/'taltech.csv')
        cls.primary, = (r for r in cls.results if r['role'] == 'primary')

    def test_lock_rejects_altered_plan(self):
        with patch.object(t, 'PROTOCOL', t.LOCK), self.assertRaises(ValueError):
            t.verify()

    def test_frames(self):
        frame = b'100' + b'10'*16 + b'0'*32 + b'011'
        self.assertEqual(t.parse(frame+b'\r\n\n'+frame, 2, 32), (int('10'*32, 2), {}))
        for data, reason in [(frame+frame, 'length'), (frame[:-1], 'length'),
                             (frame+b'\n'+frame, 'depth'), (b'x'+frame[1:], 'binary'),
                             (frame[:35]+b'1'+frame[36:], 'padding')]:
            self.assertEqual(t.parse(data, 1, 32), (None, {reason: 1}))

    def test_coverage_and_reference(self):
        audit = t.read_csv(t.DATA/'audit.csv')
        issues = t.read_csv(t.DATA/'issues.csv')
        self.assertEqual(sum(int(r['expected']) for r in audit), 4950)
        for r in audit:
            bad = [i for i in issues if i['macro'] == r['macro']]
            self.assertEqual(int(r['bad_files']), len({(i['chip'], i['cycle']) for i in bad}))
            self.assertEqual(r['included'] == 'True', not bad)
        self.assertEqual([int(sum(int(r[k]) for r in audit)) for k in ('bad_files','length','padding')],
                         [230, 4, 279])
        self.assertEqual(len(self.panels), 5)
        for _, panel, _ in self.panels:
            self.assertEqual(list(map(len, panel)), [84]*50)
        name, panel, truth = self.panels[0]
        self.assertEqual(name, self.lock['primary_macro'])
        self.assertAlmostEqual(truth, 5.907450358072916, places=12)
        # Variance about the sample mean cannot exceed that about the midrange.
        span = max(map(max, panel)) - min(map(min, panel))
        self.assertLess(span/(2*math.sqrt(23)), min(self.lock['targets']))

    def test_all_conditions(self):
        csv_text = subprocess.check_output([sys.executable, '-B', '-S', str(ROOT/'src/taltech.py'),
                                            '--all', '--format', 'csv'], text=True)
        self.assertEqual(list(csv.DictReader(csv_text.splitlines())), self.results)
        groups = t.read_csv(t.OUT/'taltech_conditions.csv')
        expected = [(m, target) for m, _, _ in self.panels for target in self.lock['targets']]
        self.assertEqual([(r['macro'], float(r['target_rmse_pp'])) for r in self.results], expected)
        for r in self.results:
            self.assertEqual([int(r[k]) for k in ('n24','n36','n48')], [50000,0,0])
            gain = float(r['raw_rmse_pp'])**2 - float(r['auto_rmse_pp'])**2
            self.assertAlmostEqual(gain, float(r['gain_mse_pp2']), places=12)
            self.assertLess(gain, 0)
            for key in ('boards', 'reason', 'se_group'):
                g = [s for s in groups if s['macro'] == r['macro'] and s['group'] == key
                     and s['target_rmse_pp'] == r['target_rmse_pp']]
                self.assertEqual(sum(int(s['trials']) for s in g), 50000)
                self.assertEqual(sum(int(s['applied']) for s in g), int(r['apply_count']))
                self.assertAlmostEqual(sum(int(s['trials'])*float(s['auto_gain_pp2']) for s in g)/50000, gain)

    def test_primary_replay(self):
        name, panel, truth = self.panels[0]
        row = self.primary
        self.assertEqual((row['macro'], row['target_rmse_pp']), (name, '0.4'))
        model = correction.model_for(9, .4)
        metrics, _ = correction.evaluate(panel, truth, model, .4, 50000, 20261216)
        for k, v in metrics.items():
            self.assertAlmostEqual(float(row[k]), v, places=11, msg=k)
        self.assertEqual(metrics['apply_count'], 46958)
        self.assertEqual(metrics['harm_if_applied_pct'], 100)
        self.assertEqual(metrics['auto_exceed_pct'], 37.32)

    def test_posthoc_diagnostics(self):
        _, panel, truth = self.panels[0]
        model = correction.model_for(9, .4)
        changes, applied_errors, gains = [], [], []
        for x in correction.paths(panel, .4, 50000, 20261216):
            error = x.mean - truth
            _, reason, shift = correction.decide(model, x)
            if reason == 'apply':
                applied_errors.append(error)
                changes.append(-shift)
                gains.append(error**2 - (error-shift)**2)
            else:
                gains.append(0.)
        self.assertAlmostEqual(statistics.mean(applied_errors), .001665995462, places=10)
        self.assertAlmostEqual(statistics.mean(changes), .387538686656, places=10)
        self.assertAlmostEqual(statistics.stdev(gains)/math.sqrt(len(gains)),
                               float(self.primary['conditional_mcse_pp2']), places=12)


if __name__ == '__main__':
    unittest.main()
