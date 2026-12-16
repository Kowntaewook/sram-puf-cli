"""Only the Python standard library is needed for the offline replay."""
import csv
import json
import math
import random
import statistics
import subprocess
import sys
import unittest
from collections import Counter
from itertools import combinations
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import boot


class BootStudy(unittest.TestCase):
    def cli(self, *args, code=0):
        run = subprocess.run([sys.executable, '-S', str(ROOT / 'puf.py'), *args],
                             capture_output=True, text=True)
        self.assertEqual(run.returncode, code, run.stderr)
        self.assertNotIn('Traceback', run.stderr)
        return run.stdout

    def test_bias_vs_shared_reference(self):
        rows = json.loads(self.cli('bias', '--format', 'json'))
        self.assertEqual(len(rows), 2)
        for r, expected in zip(rows, (38.3576227186, 23.7089641888)):
            self.assertEqual((r['boards'], r['k'], r['design']), (48, 3, 'balanced'))
            self.assertAlmostEqual(r['reduction_pct'], expected, places=8)
        csv_text = self.cli('bias', '--all-designs', '--chip', 'xmc2016', '--format', 'csv')
        designs = list(csv.DictReader(csv_text.splitlines()))
        self.assertEqual(len(designs), 16)
        self.assertEqual(sum(r['k'] == '9' for r in designs), 1)

    def test_assignment(self):
        boards, slots = boot.draw(random.Random(14), 143)
        self.assertEqual(len(set(boards)), 48)
        self.assertEqual(len(slots), 48)
        for start in range(0, 48, 12):
            pairs = Counter(p for s in slots[start:start+12]
                            for p in combinations(boot.TRIPLES[s], 2))
            self.assertEqual(pairs, Counter(boot.PAIRS))

    def test_online_rule_and_cap(self):
        def stream():
            yield from [2., 4.] * 12
            self.fail('read a future board')
        first = boot.stop(boot.checkpoints(stream()), 0.3, 0.)
        self.assertEqual(first, (24, 3., True))
        q = list(boot.checkpoints([2., 4.] * 24))
        self.assertAlmostEqual(q[0][2], statistics.stdev([2., 4.] * 12) / math.sqrt(24))
        self.assertEqual(boot.stop(q, 0.19, 0.), (36, 3., True))
        self.assertEqual(boot.stop(q, 0.15, 0.), (48, 3., True))
        self.assertEqual(boot.stop(q, 0.3, 0.31), (48, 3., False))
        self.assertEqual(boot.stop([(24, 1., 0.)], 0.5, -0.5), (24, 1., True))

    def test_reference_does_not_drive_stopping(self):
        real_meta = boot.metadata

        def shifted(chip):
            data = real_meta(chip)
            if chip == 'XMC2016':
                data['all101_pct'] += 1
            return data

        def simulate():
            return boot.replay('XMC2016', [0.4], 250, 123)

        baseline = simulate()
        with patch.object(boot, 'metadata', shifted):
            alternative = simulate()
        self.assertEqual(baseline, simulate())
        for a, b in zip(baseline, alternative):
            self.assertAlmostEqual(a['bias_pp'] - b['bias_pp'], 1)
            for key in ('n24', 'n36', 'n48', 'early_stop_pct', 'cap_unmet_pct', 'prior_bias_pp'):
                self.assertEqual(a[key], b[key])
            if a['policy'] == 'adaptive':
                self.assertEqual(a['prior_chip'], 'XMC2015')

    def test_paired_losses_and_accounting(self):
        out = self.cli('adaptive', '--chip', 'xmc2016', '--trials', '500', '--format', 'json')
        rows = json.loads(out)
        self.assertEqual(len(rows), 10)
        for window in boot.WINDOWS:
            policy = {r['policy']: r for r in rows if r['window'] == window}
            a = policy['adaptive']
            self.assertEqual(a['n24'] + a['n36'] + a['n48'], 500)
            self.assertAlmostEqual(a['early_stop_pct'], 100 * (a['n24'] + a['n36']) / 500)
            self.assertLessEqual(a['cap_unmet_pct'], 100 * a['n48'] / 500)
            self.assertAlmostEqual(a['mean_reads'], a['mean_boards'] * 3)
            self.assertAlmostEqual(a['mean_physical_cycles'], a['mean_boards'] * 101)
            self.assertAlmostEqual(a['mean_cost_krw'], (992765*a['n24'] + 1483637*a['n36']
                                                          + 1985529*a['n48']) / 500)
            self.assertAlmostEqual(a['bias_pp']**2 + a['sd_pp']**2, a['rmse_pp']**2)
            for mode in ('se_only', 'fixed48'):
                self.assertAlmostEqual(a[f'delta_mse_vs_{mode}_pp2'],
                                       a['rmse_pp']**2 - policy[mode]['rmse_pp']**2)
        stat = boot.PairedLoss()
        for diff in (1., 3., 5.):
            stat.add(diff)
        self.assertAlmostEqual(stat.stats(3)[1], 2 / math.sqrt(3))

    def test_strict_and_loose_targets(self):
        data = boot.replay('XMC2015', [0.2, 100.], 150, 3)
        for r in data:
            if r['policy'] != 'adaptive':
                continue
            strict = r['target_rmse_pp'] == 0.2
            self.assertEqual(r['mean_boards'], 48 if strict else 24)
            self.assertEqual(r['cap_unmet_pct'], 100 if strict else 0)
            fixed = next(x for x in data if x['window'] == r['window'] and
                         x['policy'] == ('fixed48' if strict else 'fixed24'))
            self.assertEqual(fixed['rmse_pp'], r['rmse_pp'])
        out = self.cli('adaptive', '--trials', '1', '--format', 'csv')
        self.assertEqual(len(list(csv.DictReader(out.splitlines()))), 20)

    def test_bad_args(self):
        for flag, val in [('--chip', 'STM32'), ('--trials', '0'), ('--target-rmse', 'nan'),
                          ('--target-rmse', '0'), ('--target-rmse', 'inf')]:
            self.cli('adaptive', flag, val, code=2)


if __name__ == '__main__':
    unittest.main()
