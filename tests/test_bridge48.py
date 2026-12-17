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
import bridge48 as cli
import bridge48_method as rule
import bridge48_report as report

try:
    import numpy as np
    import bridge48_study as study
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Replay(unittest.TestCase):
    def test_history(self):
        from statistics import fmean
        rows = report.read('historical')
        self.assertEqual(rows,list(report.historical()))
        self.assertEqual(len(rows),176)
        self.assertEqual(sum(r['union97'] for r in rows),97)
        self.assertEqual(sum(r['focus'] and r['xmc2015'] for r in rows),13)
        for label,n,rise in [('xmc2015',88,16.43),('focus',22,18.28)]:
            sub = [r for r in rows if r[label]]
            self.assertEqual(len(sub),n)
            old, new = [fmean(abs(r[k]) for r in sub) for k in ('stable_bias','narrow_bias')]
            self.assertEqual(round(100*(new/old-1),2),rise)
        for r in rows:
            self.assertAlmostEqual(r['mse_change'],r['bias2_change']+r['variance_change'])
            if r['stop']=='all':
                self.assertAlmostEqual(r['narrow_shift']-r['median_gap'],r['narrow_bias'])
            else:
                self.assertIsNone(r['median_gap'])

    def test_controls(self):
        rows = report.read('ablation')
        self.assertEqual(len(rows),128)
        self.assertEqual(sum(r['focus'] for r in rows),21)
        self.assertEqual(sum(r['xmc2015'] for r in rows),64)
        for r in rows:
            self.assertAlmostEqual(r['bridge_bias'],(r['residuals_bias']+r['fallback_bias'])/2)
            self.assertLessEqual(r['bridge_rmse'],(r['residuals_rmse']+r['fallback_rmse'])/2+1e-10)
        for year in ('XMC2015','XMC2016'):
            self.assertEqual(rule.models()[year],rule.fallback())

    def test_residuals_remove_endpoint_effects(self):
        pairs = rule.prior.old.boot.PAIRS
        levels = [1.2, 0., 4., .1, .3, 1., 1., .5, 2.]
        effects = [levels[a]+levels[b] for a,b in pairs]
        for x in rule.profile(effects):
            self.assertAlmostEqual(x,0.)
        raw = [(a-b)**2/12 for a,b in pairs]
        shifted = [v+x for v,x in zip(raw,effects)]
        for x,y in zip(rule.profile(raw),rule.profile(shifted),strict=True):
            self.assertAlmostEqual(x,y)
        self.assertLess(rule.profile(raw)[0],rule.profile(raw)[-1])

    def test_support_before_measurement(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        a,b,c = [rule.calculate(data,143,.5,24,t) for t in rule.SCOPES]
        self.assertAlmostEqual(b['verification_pct'],(a['verification_pct']+c['verification_pct'])/2)
        for r in (b,c):
            self.assertAlmostEqual(r['width_pp'],a['width_pp'])
            self.assertEqual(a['records'],r['records'])
        with self.assertRaises(ValueError):
            rule.calculate(data,143,.5,24,'invalid')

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
                for name, parts in bank.items():
                    ref = bank[report.REFERENCE[name]]['pooled']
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
                    self.assertEqual(r['width_pp'],bank['narrow']['pooled']['width_pp'])

    def test_reports(self):
        main,extra = report.read('xmc'),report.read('extra')
        self.assertEqual(list(report.primary()),main)
        sets = report.groups(main,extra)
        self.assertEqual(list(report.diagnosis(sets)),report.read('diagnosis'))
        summary = [r for s in ('fresh','confirm','pooled')
                   for r in report.summary(report.groups(main,extra,s),s)]
        self.assertEqual(summary,report.read('summary'))
        self.assertEqual(len(sets['total']),176)
        for sample in ('fresh','confirm','pooled'):
            for row in summary:
                if row['sample'] != sample or row['method'] == row['reference']:
                    continue
                if row['group'] == 'total':
                    self.assertEqual(row['observed95'],176)
                    self.assertEqual(row['simultaneous95'],176)
                if row['group'] == 'prior22' and row['method'] == 'bridge_window':
                    self.assertEqual(row['both'],22)
            for group in ('total','XMC2015','prior22'):
                for metric in ('abs_bias_pp','rmse_pp'):
                    numbers = {r['method']:r[metric] for r in summary
                               if r['sample']==sample and r['group']==group}
                    self.assertLess(numbers['bridge_window'],numbers['narrow_window'])
                    if group=='total':
                        self.assertLess(numbers['bridge'],numbers['narrow'])
                        self.assertLess(numbers['bridge_year'],numbers['narrow_year'])
        for bank in sets['total']:
            for _,new in rule.PAIRS:
                self.assertGreaterEqual(bank[new]['simultaneous_low_pct'],95.)
        self.assertEqual(len(sets['union97']),97)
        self.assertEqual(len(sets['other79']),79)
        regressions = {(r['panel'],r['target'],r['stop']) for r in report.read('diagnosis')
                       if r['abs_gain_pp'] < 0 and r['rmse_gain_pp'] < 0}
        self.assertEqual(regressions,{('XMC2015_block_02',t,'all') for t in (.2,.3)})
        cells = report.cells(main+extra)
        for row in report.read('diagnosis'):
            b = cells[row['panel'],row['target'],row['stop']]
            self.assertEqual(row['narrow_bias'],b['narrow_window']['bias_pp'])
            self.assertEqual(row['bridge_bias'],b['bridge_window']['bias_pp'])
        for r in main:
            condition = r['target']==.5 and r['stop']==48
            self.assertEqual(r['source']=='conditional',condition)
            if r['sample']=='pooled' and condition:
                self.assertEqual(r['trials'],180000)
        ordinary = report.cells(report.read('ordinary'))
        for (p,t,stop),bank in report.cells(main).items():
            if stop=='all':
                for field in ('hits','trials'):
                    self.assertEqual(bank['bridge'][field],
                                     sum(ordinary[p,t,k]['bridge'][field] for k in (24,36,48)))
        for m in sets['all']+sets['extra']:
            self.assertEqual(m['bridge']['trials'],2400000)

    def test_acquisition(self):
        bills = report.read('cost')
        self.assertEqual(len(bills),1152)
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method']=='narrow':
                self.assertIn(dict(r,method='bridge'),bills)
        self.assertEqual(list(report.budgets()),report.read('budget'))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_refit_does_not_use_omitted_frames(self):
        rng = np.random.default_rng(73)
        stats = {}
        for p in study.old.PANELS:
            for w in study.EXTRA[:2]:
                x = rng.normal(size=(80,rule.SIZE+1))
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
            bank = study.intervals(panels, 'block_04', y, ids, selected, var, t, ns)
            previous = study.prev.intervals(panels, 'block_04', y, ids, selected, var, t, ns)
            for m,_ in rule.PAIRS:
                np.testing.assert_array_equal(bank[m],previous[m])
            rng = np.random.default_rng([811,len(y),n,925])
            x = rng.binomial(160, y[ids[:,:n]]/100)
            for stop in set(ns):
                i = np.flatnonzero(ns==stop)[0]
                prefix = [dict(pairs_pct=pairs[ids[i,j]].tolist(), mismatches=int(x[i,j]),
                               triple=[k+1 for k in study.boot.TRIPLES[cols[i,j]]]) for j in range(n)]
                result = cli.calculate(dict(prefix=prefix,continuation_pct=selected[i,n:stop].tolist()),
                                       len(y),t,int(stop))
                self.assertAlmostEqual(result['verification_pct'],bank['bridge'][0,i]+y.mean())
                self.assertAlmostEqual(result['width_pp'],2.*bank['narrow'][1,i])
                med, features = rule.features(prefix,int(stop),t)
                self.assertEqual(len(features),rule.SIZE)
                for method, model in [('bridge_year',panels), ('bridge_window','block_04')]:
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
            cmd = [sys.executable,'-BS','src/bridge48.py',*args,'--format','json']
            return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
        self.assertEqual(len(json.loads(call('--view','diagnosis','--focus').stdout)),22)
        self.assertEqual(len(json.loads(call('--view','rare','--method','bridge').stdout)),6)
        self.assertEqual(call('--scope','new-window').returncode,2)
        live = ['--total','143','--target-rmse','.5']
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42').stdout)),48)
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42','--addresses','100').stdout)),3840)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','24').returncode,0)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','36').returncode,2)
