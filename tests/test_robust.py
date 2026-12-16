"""Contracts for the tail adjustment and the paired distribution comparisons."""
from collections import Counter
from dataclasses import asdict, replace
from decimal import Decimal
import json
import math
from pathlib import Path
import statistics as stats
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import boot
import guard_study
import distributions as dist
import robust
import robust_study as study
import tail_adjustment as tail

OUT = ROOT/'results/robust'


class AdjustmentTests(unittest.TestCase):
    block = [20,37,38,39,40,41,42,43,44,45,46,47]

    def test_prefix_only_and_location_invariance(self):
        def values():
            yield from [Decimal(v)/10 for v in self.block*2]
            self.fail('A score beyond the stopping point was accessed')
        x,a = tail.observe(values(),.4,9)
        self.assertEqual((x.boards,a.reason,a.weight),(24,'lower',1))
        y,b = tail.observe((Decimal(v)/10 + 2 for v in self.block*4),.4,9)
        self.assertEqual(a,b)
        self.assertAlmostEqual(y.mean-x.mean,2)
        self.assertEqual(tail.individual([4]*24,9,.4)['reason'],'spread')
        self.assertEqual(tail.individual([4,4.5]*12,9,.4)['reason'],'no_tail')
        self.assertFalse(tail.individual([0,15]*24,9,.4)['threshold_met'])

    def test_repetition_changes_weight_without_changing_marginals(self):
        mixed = [20,42,47,39,43,46,45,41,37,38,44,40]
        def apply(second):
            return tail.individual([v/10 for v in self.block+second],9,.4)
        match, partial, reverse = map(apply,[self.block,mixed,self.block[::-1]])
        self.assertEqual((match['repeat'],match['weight']),(1,1))
        self.assertEqual(match['full_shift_pp'],partial['full_shift_pp'])
        self.assertTrue(0 < partial['weight'] < 1)
        self.assertAlmostEqual(partial['weight'],partial['repeat']/tail.history().repeat)
        self.assertAlmostEqual(partial['shift_pp'],partial['weight']*partial['full_shift_pp'])
        self.assertEqual(reverse['reason'],'no_repeat')
        self.assertEqual(reverse['raw_pct'],reverse['estimate_pct'])
        self.assertEqual(tail.agreement([6]*24,0,100),0)
        self.assertEqual(tail.agreement([1,-1]*6+[-1,1]*6,-4,4),-1)

    def test_whole_proposal_and_range_check(self):
        values = json.loads((ROOT/'examples/xmc2016_scores.json').read_text())
        x,a = tail.observe(values,.4,101)
        self.assertEqual((x.boards,a.reason,a.weight),(24,'upper',1))
        prefix = values[:24]
        q1,med,q3 = stats.quantiles(prefix,method='inclusive')
        w = q3-q1
        winsor = stats.mean(min(q3+1.5*w,max(q1-1.5*w,v)) for v in prefix)
        h = tail.history()
        scale = max(w/h.width,((med-min(prefix))/h.lower+(max(prefix)-med)/h.upper)/2)
        self.assertAlmostEqual(x.mean-a.shift,winsor+scale*h.gap101,places=13)
        self.assertAlmostEqual(x.mean-a.shift,4.014797501142487)
        ticks = [round(Decimal(str(v))*tail.SCALE) for v in prefix]
        outside = tail.decide(ticks,x,9,replace(h,gap9=100))
        self.assertEqual((outside.reason,outside.weight,outside.shift),('outside',0,0))
        with self.assertRaises(ValueError):
            tail.decide(ticks+[0],x,9,h)

    def test_cli(self):
        def invoke(*args,data=None,code=0):
            proc = subprocess.run([sys.executable,'-B','-S',str(ROOT/'src/robust.py'),*args],
                                  input=data,text=True,capture_output=True)
            self.assertEqual(proc.returncode,code,proc.stderr)
            self.assertNotIn('Traceback',proc.stderr)
            return proc.stdout
        scores = (ROOT/'examples/taltech_p6_scores.json').read_text()
        opt = ['--scores','-','--reference','9']
        row, = json.loads(invoke(*opt,'--format','json',data=scores))
        self.assertFalse(row['applied'])
        self.assertEqual(row['reason'],'no_tail')
        for bad in [[3]*23, [True]*24, [0,15]*12, [-1]*24]:
            invoke(*opt,data=json.dumps(bad),code=2)
        invoke('--scores','-',code=2)
        invoke('--view','summary','--target-rmse','.3',code=2)
        self.assertEqual(len(json.loads(invoke('--view','shape','--format','json'))),51)
        self.assertEqual(len(invoke('--view','variance','--all','--format','csv').splitlines()),137)
        self.assertEqual(len(json.loads(invoke('--view','recovery','--format','json'))),23)
        self.assertIn('0.0005%',invoke('--view','recheck'))
        self.assertIn('중점',invoke())


class BenchmarkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panels = list(guard_study.panels(study.verify()))
        cls.tables = {key:robust.saved(key) for key in ('original','repeat','variance','shape')}

    def test_frozen_calibration_and_transformations(self):
        spec = json.loads((OUT/'calibration.json').read_text())
        self.assertEqual(spec['hashes'],study.HASHES)
        for k,v in asdict(tail.history()).items():
            self.assertAlmostEqual(v,spec['calibration'][k],places=12)
        status = Counter()
        for name,panel,y,ref in self.panels:
            start = dist.moments(v for row in panel for v in row)
            for data,truth,r in dist.cases(panel,y,ref):
                status[r['family'],r['status']] += 1
                if data is None:
                    self.assertIsNone(truth)
                    if r['status']=='outside_score_range':
                        self.assertLess(r['min_pct'],0)
                    else:
                        self.assertEqual((ref,r['family']),(101,'shape'))
                    continue
                values = [v for row in data for v in row]
                self.assertGreaterEqual(min(values),0)
                self.assertLessEqual(max(values),200/3)
                self.assertAlmostEqual(stats.fmean(values),start.mean)
                self.assertAlmostEqual(stats.pstdev(values),start.sd*r['sd_factor'])
                expected = stats.fmean(values) if ref==9 else start.mean+r['sd_factor']*(y-start.mean)
                self.assertAlmostEqual(truth,expected)
                if r['family']=='variance':
                    self.assertAlmostEqual(r['skew'],start.skew)
                    self.assertAlmostEqual(r['kurtosis'],start.kurtosis)
                if r['scenario'].startswith('chip_'):
                    for before,after in zip(panel,data,strict=True):
                        delta = [a-b for a,b in zip(after,before,strict=True)]
                        self.assertLess(max(delta)-min(delta),1e-12)
        self.assertEqual(status, {('original','included'):8,('variance','included'):34,
            ('shape','included'):51,('shape','no_nonlinear_reference'):8,
            ('variance','outside_score_range'):6,('shape','outside_score_range'):5})
        self.assertEqual(status,Counter((r['family'],r['status']) for r in robust.saved('audit')))

    def test_paired_metrics_and_prior_compatibility(self):
        tables = self.tables
        self.assertEqual([len(rows) for rows in tables.values()],[32,32,136,204])
        self.assertEqual(sum(r['trials'] for rows in tables.values() for r in rows),10000000)
        self.assertEqual(list(study.summarize(tables)),robust.saved('summary'))
        recovery = study.compare_prior(tables['original'])
        self.assertEqual(recovery,robust.saved('recovery'))
        keys = {(r['panel'],r['reference'],r['target_rmse_pp']) for r in recovery}
        self.assertEqual(len(keys),23)
        for view,rows in tables.items():
            if view in ('original','repeat'):
                self.assertTrue(all(r['changed_plus2']==0 and r['max_translation_error_pp']<1e-12 for r in rows))
                subset = [r for r in rows if (r['panel'],r['reference'],r['target_rmse_pp']) in keys]
                for method,expected in [('relative',{'win':23}),('midpoint',{'win':9,'tie':14})]:
                    self.assertEqual(Counter(study.judge(r['robust_rmse_pp'],r[method+'_rmse_pp'])
                                             for r in subset),expected)
            for r in rows:
                self.assertEqual(r['n24']+r['n36']+r['n48'],r['trials'])
                self.assertEqual(r['different_stop'],0)
                self.assertEqual(sum(r[k] for k in tail.LABELS),r['trials'])
                self.assertEqual(r['applied'],r['upper']+r['lower'])
                self.assertLessEqual(r['improved']+r['harmed'],r['applied'])
                self.assertEqual(r['harm_if_applied_pct'] is None,r['applied']==0)
                for k in study.BASES:
                    self.assertAlmostEqual(r[k+'_minus_robust_mse_pp2'],
                        r[k+'_rmse_pp']**2-r['robust_rmse_pp']**2,places=11)
                    self.assertGreaterEqual(r[k+'_mcse_pp2'],0)

    def test_repeatable_scoring_without_truth_in_decisions(self):
        _,panel,truth,ref = self.panels[1]
        a,b = (study.evaluate(panel,y,ref,.4,500,boot.SEED,True) for y in [truth,truth+1])
        for k in ('n24','n36','n48','applied','relative_count','midpoint_count','partial',*tail.LABELS):
            self.assertEqual(a[k],b[k])
        self.assertNotEqual(a['robust_rmse_pp'],b['robust_rmse_pp'])
        self.assertEqual(a['changed_plus2'],0)
        self.assertTrue(0<a['partial']<a['applied'])
        self.assertTrue(math.isfinite(a['robust_rmse_pp']))

    def test_post_hoc_subset_separate_from_primary_counts(self):
        rows = robust.saved('recheck')
        self.assertEqual(len(rows),16)
        def key(r):
            return r['panel'],r['reference'],r['scenario'],r['target_rmse_pp']
        expected = set()
        for view in ('original','variance','shape'):
            main = self.tables[view]
            expected.update(key(r) for r in main if r['robust_rmse_pp']>r['relative_rmse_pp']+1e-12)
            for comp in ('midpoint_rmse_pp','raw_rmse_pp'):
                worst = max(main,key=lambda r:r['robust_rmse_pp']-r[comp])
                if worst['robust_rmse_pp']>worst[comp]+1e-12:
                    expected.add(key(worst))
        self.assertEqual(expected,{key(r) for r in rows})
        for r in rows:
            self.assertEqual((r['trials'],r['seed']),(200000,20261218))
            self.assertEqual(r['n24']+r['n36']+r['n48'],r['trials'])


if __name__ == '__main__':
    unittest.main()
