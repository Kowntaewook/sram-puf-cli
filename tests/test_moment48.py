"""Verify the frozen populations, original design and paired XMC comparison."""
from collections import defaultdict
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from statistics import NormalDist
import interval_method as ci
import moment48 as cli
import moment48_method as rule
import moment48_report as report

try:
    import numpy as np
    import moment48_study as study
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Replay(unittest.TestCase):
    def test_history(self):
        old = report.read('historical')
        self.assertEqual(old,list(report.historical()))
        self.assertEqual(len(old),72)
        self.assertEqual(sum(r['rmse_up'] for r in old),64)
        focus = [r for r in old if r['focus']]
        self.assertEqual(len(focus),28)
        self.assertEqual(sum(r['rmse_up'] for r in focus),26)
        self.assertEqual(sum(r['variance_change']>0 for r in old),66)
        for row in old:
            self.assertAlmostEqual(row['mse_change'],row['variance_change']+row['bias_squared_change'])
            self.assertAlmostEqual(row['mse_change'],row['core_mse_change']+row['tail_mse_change'])
            self.assertEqual(row['focus'],int(row['abs_increase_pp']>0))

    def test_paired_means(self):
        z = NormalDist().inv_cdf(1-.05/176)
        for view in ('ordinary','rare','extra'):
            grouped = defaultdict(lambda:defaultdict(dict))
            for r in report.read(view):
                grouped[r['panel'],r['target'],r['stop']][r['method']][r['sample']]=r
                self.assertEqual(r['invalid'],0)
                self.assertEqual(r['near'],ci.coverage(r['hits'],r['trials'])['near'])
                self.assertEqual(r['observed95'],int(r['hits']*20>=19*r['trials']))
                self.assertEqual(r['lower95'],int(r['low_pct']>=95))
                # Invert the score test at the nominal floor independently.
                n = r['trials']
                self.assertEqual(r['simultaneous95'],
                                 int(r['hits']-.95*n >= z*math.sqrt(n*.95*.05)))
            for bank in grouped.values():
                self.assertEqual(set(bank),set(report.METHODS))
                ref = bank['adjusted']['pooled']
                for name, parts in bank.items():
                    a,b,r = [parts[s] for s in ('fresh','confirm','pooled')]
                    for field in ('hits','trials','gained','lost'):
                        self.assertEqual(a[field]+b[field],r[field])
                    self.assertEqual(r['hits']-ref['hits'],r['gained']-r['lost'])
                    self.assertAlmostEqual(r['bias_delta_pp'],r['bias_pp']-ref['bias_pp'])
                    self.assertAlmostEqual(r['mse_delta'],r['rmse_pp']**2-ref['rmse_pp']**2)
                    for delta,m2,se in [('bias_delta_pp','delta_second_moment','bias_delta_mcse_pp'),
                                        ('mse_delta','mse_second_moment','mse_delta_mcse')]:
                        n = r['trials']
                        second = sum(q[m2]*q['trials'] for q in (a,b))/n
                        self.assertAlmostEqual(r[se],math.sqrt(max(0,second-r[delta]**2)/(n-1)))
                    factor = .90 if name in ('joint','omit_year','omit_window') else 1.
                    self.assertAlmostEqual(r['width_pp'],factor*ref['width_pp'])

    def test_reports(self):
        main,extra = report.read('xmc'),report.read('extra')
        self.assertEqual(list(report.primary()),main)
        sets = report.groups(main,extra)
        self.assertEqual(list(report.diagnosis(sets)),report.read('diagnosis'))
        summary = [r for s in ('fresh','confirm','pooled')
                   for r in report.summary(report.groups(main,extra,s),s)]
        self.assertEqual(summary,report.read('summary'))
        self.assertEqual(len(sets['total']),176)
        self.assertEqual(len(sets['focus28']),28)
        for sample in ('fresh','confirm','pooled'):
            for bank in report.groups(main,extra,sample)['stops']:
                self.assertLess(abs(bank['joint']['bias_pp']),abs(bank['adjusted']['bias_pp']))
                self.assertLess(bank['joint']['rmse_pp'],bank['adjusted']['rmse_pp'])
        for group in ('focus28','prior17','stops','all','early','extra'):
            for metric in ('abs_bias_pp','rmse_pp'):
                numbers = {r['method']:r[metric] for r in summary
                           if r['sample']=='pooled' and r['group']==group}
                self.assertLess(numbers['joint'],numbers['adjusted'])
        for m in sets['total']:
            self.assertGreaterEqual(m['joint']['simultaneous_low_pct'],95.)
        for r in main:
            condition = r['target']==.5 and r['stop']==48
            self.assertEqual(r['source']=='conditional',condition)
            if r['sample']=='pooled' and condition:
                self.assertEqual(r['trials'],180000)
        ordinary = report.cells(report.read('ordinary'))
        for (p,t,stop),bank in report.cells(main).items():
            if stop=='all':
                for field in ('hits','trials'):
                    self.assertEqual(bank['joint'][field],
                                     sum(ordinary[p,t,k]['joint'][field] for k in (24,36,48)))
        for m in sets['all']+sets['extra']:
            self.assertEqual(m['joint']['trials'],2400000)

    def test_acquisition(self):
        bills = report.read('cost')
        self.assertEqual(len(bills),1440)
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method']=='joint':
                self.assertIn(dict(r,method='adjusted'),bills)
        self.assertEqual(list(report.budgets()),report.read('budget'))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_refit_does_not_use_omitted_frames(self):
        rng = np.random.default_rng(73)
        stats = {}
        for p in study.old.PANELS:
            for w in study.EXTRA[:2]:
                x = rng.normal(size=(80,43))
                x[:,1] = 1.
                stats[p+'_'+w,.3,'all'] = x.T@x
        before = study.fit.solve(stats)
        del stats['XMC2016_block_02',.3,'all']
        after = study.fit.solve(stats)
        for name in ('XMC2016','block_02'):
            self.assertEqual(before[name],after[name])
        self.assertNotEqual(before['joint'],after['joint'])

    @unittest.skipIf(np is None, 'NumPy required')
    def test_frozen_filter_and_calculation(self):
        study.verify()
        with TemporaryDirectory() as tmp:
            exe = study.rare.build(tmp)
            rows, totals = study.conditional(exe, 'XMC2015', 'fresh', 50)
            self.assertEqual(len(rows), 18)
            self.assertTrue(all(r['retained']==50 for r in totals))
        panels = 'XMC2016'
        ids, cols = study.budget.draw(panels, 811, 300)
        y, selected, var, stops = study.assignments(panels, 'block_04', ids, cols)
        with np.load(study.boot.DATA/'xmc2016.npz') as archive:
            data = archive['counts'][:,archive['windows'].tolist().index('block_04')].astype(float)
            pairs = data*100/study.boot.metadata(panels)['bits']
        for t, ns in stops.items():
            n = rule.prior.old.old.base.prefix(len(y), t)
            bank = study.intervals(panels, 'block_04', y, ids, selected, var, 811, t, ns)
            previous, (outside,_,_) = study.prev.intervals(y, ids, selected, var, 811, t, ns)
            for m in ('weighted','adjusted'):
                np.testing.assert_array_equal(bank[m],previous[m])
            rng = np.random.default_rng([811,len(y),n,925])
            x = rng.binomial(160, y[ids[:,:n]]/100)
            for stop, outer in set(zip(ns, outside)):
                i = np.flatnonzero((ns==stop) & (outside==outer))[0]
                prefix = [dict(pairs_pct=pairs[ids[i,j]].tolist(), mismatches=int(x[i,j]),
                               triple=[k+1 for k in study.boot.TRIPLES[cols[i,j]]]) for j in range(n)]
                result = cli.calculate(dict(prefix=prefix,continuation_pct=selected[i,n:stop].tolist()),
                                       len(y),t,int(stop))
                self.assertAlmostEqual(result['verification_pct'],bank['joint'][0,i]+y.mean())
                self.assertAlmostEqual(result['width_pp'],1.8*bank['adjusted'][1,i])
                med, features = rule.features(prefix,int(stop),t)
                self.assertEqual(len(features),42)
                for method, model in [('omit_year',panels), ('omit_window','block_04')]:
                    pred = med+np.dot(features,rule.models()[model])
                    self.assertAlmostEqual(pred, bank[method][0,i]+y.mean())
                self.assertEqual(result['records'],9*n+3*max(0,stop-n))


class Live(unittest.TestCase):
    def test_planning_and_stop_checks(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        expected = rule.prior.old.schedule(143,.5,42)
        plan = cli.plan(143,.5,42)
        self.assertEqual(len({r['board'] for r in plan}),48)
        self.assertEqual([r['triple'] for r in plan[:24]],[r['triple'] for r in expected])
        self.assertEqual(cli.calculate(data,143,.5,24)['records'],216)
        with self.assertRaises(ValueError):
            cli.calculate(dict(data,continuation_pct=[3.]*24),143,.5,48)
        with self.assertRaises(ValueError):
            cli.calculate(dict(data,continuation_pct=[3.]),143,.5,24)
        data['prefix'][-1]['triple'] = data['prefix'][0]['triple']
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,24)

    def test_no_bit_noise_in_center(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        before = cli.calculate(data,143,.5,24)
        for row in data['prefix']:
            row['mismatches'] = 0
        self.assertEqual(before,cli.calculate(data,143,.5,24))
        data['prefix'][0]['mismatches'] = 161
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,24)

    def test_center_moves_with_all_pair_scores(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        before = cli.calculate(data,143,.5,24)
        for row in data['prefix']:
            row['pairs_pct'] = [v+1.25 for v in row['pairs_pct']]
        after = cli.calculate(data,143,.5,24)
        self.assertAlmostEqual(after['verification_pct']-before['verification_pct'],1.25)

    def test_cli_without_site_packages(self):
        def call(*args):
            cmd = [sys.executable,'-BS','src/moment48.py',*args,'--format','json']
            return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
        self.assertEqual(len(json.loads(call('--view','diagnosis','--focus').stdout)),28)
        self.assertEqual(len(json.loads(call('--view','rare','--method','joint').stdout)),6)
        live = ['--total','143','--target-rmse','.5']
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42').stdout)),48)
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42','--addresses','100').stdout)),3840)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','24').returncode,0)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','36').returncode,2)
