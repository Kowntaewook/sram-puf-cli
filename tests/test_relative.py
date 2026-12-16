"""Translation invariance, exact ties and paired comparisons."""
from decimal import Decimal
import json
import math
from pathlib import Path
import random
import statistics
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
import boot
import correction as c
import guard
import relative as r
import relative_study as study
import taltech as t


class Relative(unittest.TestCase):
    def cli(self, *args, data=None, code=0):
        proc = subprocess.run([sys.executable, '-B', '-S', str(ROOT/'src/relative.py'), *args],
                              text=True, input=data, capture_output=True)
        self.assertEqual(proc.returncode, code, proc.stderr)
        self.assertNotIn('Traceback', proc.stderr)
        return proc.stdout

    def test_exact_stop_and_threshold_report(self):
        for delta in (0,2,33):
            values = [Decimal('14.6')+delta] + [5+delta]*47
            x = r.observe(values, .4)
            self.assertEqual((x.boards, x.se, x.threshold_met), (24,.4,True))
        for last, met in [('19.2', True),('19.200000000000000001', False)]:
            data = '[' + last + ',0'*47 + ']'
            row, = json.loads(self.cli('--reference','9','--scores','-','--format','json',data=data))
            self.assertEqual((row['boards'],row['threshold_met']), (48,met))

    def test_statistics_and_stream(self):
        rng = random.Random(10)
        for multiplier in (1, 3, 9):
            values = [multiplier*rng.randrange(1000)/100 for _ in range(48)]
            x = r.observe(values, .4)
            prefix = values[:x.boards]
            q1, _, q3 = statistics.quantiles(prefix,method='inclusive')
            self.assertAlmostEqual(x.iqr, q3-q1)
            self.assertAlmostEqual(x.se, statistics.stdev(prefix)/math.sqrt(x.boards))
            self.assertAlmostEqual(x.lower_gap, statistics.mean(prefix)-min(prefix))
            self.assertAlmostEqual(x.upper_gap, max(prefix)-statistics.mean(prefix))
        def scores():
            yield from [4,5]*12
            self.fail('read past stop')
        self.assertEqual(r.observe(scores(),.4).boards,24)

    def test_range_direction_and_conflict(self):
        x = r.Sample(36,4,.2,.45,1,3,True)
        self.assertEqual(r.checks(x,.5,-.25), (False,False,True))
        self.assertEqual(r.checks(x,-.5,-.25), (False,True,False))
        self.assertEqual(r.checks(x,.5,-.24), (False,False,False))
        self.assertTrue(r.checks(x,1.1,0)[0])
        self.assertFalse(r.checks(x,-1.1,0)[0])
        self.assertTrue(r.checks(x,-3.1,0)[0])
        # The old physical limit used to change the reason after translation.
        for delta in (0,95):
            y = r.individual([Decimal('4.4')+delta]*7+[5+delta]*17,9,.4)
            self.assertEqual(y['reason'], 'outside_scores')
            self.assertEqual(y['estimate_pct'],y['raw_pct'])

    def test_exact_decimal_translation_and_no_future(self):
        for example, ref, delta, applied in [('taltech_p6',9,-2,False), ('xmc2016',101,2,True),
                                             ('stm32',9,10,False)]:
            path = ROOT/'examples'/f'{example}_scores.json'
            values = json.loads(path.read_text(),parse_float=Decimal)
            a = r.individual(values,ref,.4)
            self.assertEqual(a['applied'],applied)
            for shift in (Decimal(delta), Decimal('0.000000000000000001'), Decimal('7.125')):
                b = r.individual([z+shift for z in values],ref,.4)
                for k in a:
                    if k in ('raw_pct','estimate_pct'):
                        self.assertAlmostEqual(b[k]-a[k], float(shift),places=12)
                    else:
                        self.assertEqual(a[k],b[k])
            more = values[:a['boards']]+[100]*(48-a['boards'])
            self.assertEqual(r.individual(more,ref,.4),dict(a,unused=48-a['boards']))

    def test_invalid_scores_and_cli(self):
        for data in ('[]', 'null', '[', json.dumps([True]*24), json.dumps([101]*24),
                     json.dumps([float('nan')]*24), json.dumps([0,100]*12)):
            self.cli('--scores','-','--reference','9',data=data,code=2)
        self.cli('--scores','-',code=2)
        self.cli('--all','--target-rmse','.2',code=2)
        self.cli('--scores','-','--reference','9','--shifts',code=2)
        self.assertIn('보류',self.cli('--scores','examples/taltech_p6_scores.json','--reference','9'))

    def test_truth_only_affects_scoring(self):
        name, panel, truth = next(t.load_panels(guard.verify()))
        def run(y):
            return study.evaluate(name,panel,y,9,.4,100,13,(-2,))[0]
        a,b = run(truth),run(truth+1)
        self.assertNotEqual(a['prevented'],b['prevented'])
        for k in ('relative_count','outside_scores','large_shift','stop_conflict','n24','n36','n48'):
            self.assertEqual(a[k],b[k])
        with self.assertRaises(ValueError):
            study.evaluate(name,panel,truth,9,.4,2,13,(-10,))

    def test_summary_and_priors(self):
        rows = json.loads(self.cli('--all','--format','json'))
        self.assertEqual(len(rows),32)
        old = {(row['panel'],int(row['reference']),float(row['target_rmse_pp'])):row
               for row in t.read_csv(t.OUT/'guard.csv')}
        for row in rows:
            study.check_prior(row, old[row['panel'],row['reference'],row['target_rmse_pp']])
            self.assertEqual(row['relative_count'], row['midpoint_count']+row['reenabled']-row['extra_veto'])
            self.assertEqual(row['auto_harmed'], row['relative_harmed']+row['prevented'])
            self.assertEqual(row['auto_count']-row['relative_count'],
                             sum(row[k] for k in ('large_shift','outside_scores','stop_conflict','zero_shift')))
            self.assertEqual(row['harm_if_applied_pct'] is None,row['relative_count']==0)
            for method in ('raw','auto','midpoint'):
                self.assertAlmostEqual(row[method+'_minus_relative_mse_pp2'],
                                       row[method+'_rmse_pp']**2-row['relative_rmse_pp']**2,places=11)

    def test_shifted_rows_and_examples(self):
        rows = json.loads(self.cli('--all','--shifts','--format','json'))
        self.assertEqual(len(rows),252)
        for row in rows:
            for k in ('stop_changes','reason_changes','decision_changes'):
                self.assertEqual(row[k],0)
            self.assertLess(row['max_translation_error_pp'],1e-12)
        for name, delta, expected in [('SRAM_1024x32_m16',-2,46958),('XMC2016',2,18117)]:
            row, = [v for v in rows if v['panel']==name and v['reference']==9
                    and v['target_rmse_pp']==.4 and v['offset_pp']==delta]
            self.assertEqual(row['midpoint_changes'],expected)
            self.assertLess(row['relative_rmse_pp'],row['midpoint_rmse_pp'])

    def test_full_p6_replay(self):
        name, panel, truth = next(t.load_panels(guard.verify()))
        row, audit, _ = study.evaluate(name,panel,truth,9,.4,50000,boot.SEED,(-2,))
        self.assertEqual((row['relative_count'],row['prevented'],row['missed']),(0,46958,0))
        self.assertAlmostEqual(row['relative_rmse_pp'],.047417542077248374)
        self.assertAlmostEqual(audit[0]['midpoint_rmse_pp'],.379934180628508)
        self.assertAlmostEqual(audit[0]['midpoint_minus_relative_mse_pp2'],.1421015583132085)
        self.assertAlmostEqual(audit[0]['conditional_mcse_pp2'],.000222048662307)

    def test_grid_maxima_and_counts(self):
        rows = json.loads(self.cli('--all','--peaks','--format','json'))
        main = json.loads(self.cli('--all','--format','json'))
        shifts = json.loads(self.cli('--all','--shifts','--format','json'))
        self.assertEqual(rows,list(study.peak_rows(main,shifts)))
        self.assertEqual(sum(r['pairs'] for r in rows),12600000)
        self.assertEqual(sum(r['midpoint_changes'] for r in rows),1626855)
        self.assertEqual(sum(r['peak_reduction_pp']>1e-12 for r in rows),30)
        self.assertEqual(sum(r['peak_reduction_pp']< -1e-12 for r in rows),1)
        self.assertEqual(len(t.read_csv(t.OUT/'relative_alternatives.csv')),160)
        self.assertEqual(len(t.read_csv(t.OUT/'relative_repeat.csv')),8)
        self.cli('--shifts','--peaks',code=2)


if __name__ == '__main__':
    unittest.main()
