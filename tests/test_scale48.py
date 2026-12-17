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
import scale48 as cli
import scale48_method as rule
import scale48_report as report

try:
    import numpy as np
    import scale48_study as study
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
        focused = [r for r in rows if r['focus']]
        self.assertEqual(len(focused),14)
        a,b = [fmean(abs(r[k]) for r in focused) for k in ('narrow_bias','bridge_bias')]
        self.assertEqual(round(100*(b/a-1),2),44.59)
        self.assertEqual(sum(r['abs_increase_pp']>0 for r in focused),7)
        for r in focused:
            self.assertEqual(r['panel']=='XMC2016_block_04',r['abs_increase_pp']>0)
        for r in rows:
            self.assertAlmostEqual(r['mse_change'],r['bias2_change']+r['variance_change'])
            self.assertAlmostEqual(r['bridge_rmse']**2-r['bridge_bias']**2,
                                   r['constant_rmse']**2-r['constant_bias']**2)

    def test_controls(self):
        rows = report.read('ablation')
        self.assertEqual(len(rows),128)
        self.assertEqual(sum(r['focus'] for r in rows),13)
        for r in rows:
            self.assertAlmostEqual(r['bridge_year_bias']-r['narrow_year_bias'],
                                   r['constant']+r['signal']+r['shape'])
            self.assertAlmostEqual(r['scale_window_bias'],
                                   .8*r['equal_mix_bias']+.2*r['scale_year_bias'])
        for year in ('XMC2015','XMC2016'):
            self.assertEqual(rule.models()[year],rule.fallback())

    def test_calibration(self):
        rows = report.read('calibration')
        self.assertEqual(len(rows),528)
        for method,factor in rule.FACTORS.items():
            sub = [r for r in rows if r['method']==method]
            self.assertEqual(len(sub),176)
            self.assertEqual(factor,(math.ceil(max(r['ratio95'] for r in sub)*100)+1)/100)
            for r in sub:
                self.assertEqual(r['factor'],factor)
                self.assertLessEqual(r['ratio95'],r['ratio96'])
                self.assertTrue(0<r['noise_share']<=1)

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
        self.assertGreater(rule.profile(raw)[0],rule.profile(raw)[-1])

    def test_support_before_measurement(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        a,b,c = [rule.calculate(data,143,.5,24,t) for t in rule.SCOPES]
        prev = rule.old.calculate(data,143,.5,24)
        self.assertAlmostEqual(b['verification_pct'],.4*prev['verification_pct']+.6*c['verification_pct'])
        for r,factor in [(a,.8),(b,.73),(c,.75)]:
            self.assertAlmostEqual(r['width_pp'],prev['width_pp']*factor)
            self.assertEqual(prev['records'],r['records'])
        med,x = rule.features(data['prefix'],24,.5)
        expected = med+.23+.24*x[16]-.08*x[61]-.35*x[65]+.6*x[66]-.7*x[79]
        self.assertAlmostEqual(c['verification_pct'],expected)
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
                    for field in ('hits','trials','gained','lost','cross_hits'):
                        self.assertEqual(a[field]+b[field],r[field])
                    self.assertEqual(r['hits']-ref['hits'],r['gained']-r['lost'])
                    self.assertAlmostEqual(r['bias_delta_pp'],r['bias_pp']-ref['bias_pp'])
                    self.assertAlmostEqual(r['mse_delta'],r['rmse_pp']**2-ref['rmse_pp']**2)
                    for delta,m2,se in [('bias_delta_pp','delta_second_moment','bias_delta_mcse_pp'),
                                        ('mse_delta','mse_second_moment','mse_delta_mcse')]:
                        n = r['trials']
                        second = sum(q[m2]*q['trials'] for q in (a,b))/n
                        self.assertAlmostEqual(r[se],math.sqrt(max(0,second-r[delta]**2)/(n-1)))
                    self.assertAlmostEqual(r['width_pp'],bank['bridge']['pooled']['width_pp']*rule.FACTORS.get(name,1.))
                    self.assertAlmostEqual(r['cross_pct'],100*r['cross_hits']/r['trials'])
                    if name in rule.FACTORS:
                        self.assertLessEqual(r['hits'],r['cross_hits'])
                    else:
                        self.assertGreaterEqual(r['hits'],r['cross_hits'])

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
                if row['sample']!=sample or row['method'] not in rule.FACTORS:
                    continue
                if row['group']=='total':
                    self.assertEqual(row['observed95'],176)
                    self.assertEqual(row['simultaneous95'],176)
                if row['group']=='prior22' and row['method']=='scale_window':
                    self.assertEqual(row['both_vs_narrow'],22)
            for group in ('total','prior14'):
                for metric in ('abs_bias_pp','rmse_pp'):
                    numbers = {r['method']:r[metric] for r in summary
                               if r['sample']==sample and r['group']==group}
                    self.assertLess(numbers['scale_year'],numbers['bridge_year'])
                    if group=='total':
                        self.assertLess(numbers['scale'],numbers['bridge'])
                        self.assertLess(numbers['scale_window'],numbers['bridge_window'])
                    else:
                        self.assertLess(numbers['scale_year'],numbers['narrow_year'])
        self.assertEqual(len(sets['block04']),7)
        self.assertEqual(len(sets['other162']),162)
        cells = report.cells(main+extra)
        for row in report.read('diagnosis'):
            b = cells[row['panel'],row['target'],row['stop']]
            suffix = row['method'][len('scale'):]
            for label in ('bridge','narrow','scale'):
                self.assertEqual(row[label+'_bias'],b[label+suffix]['bias_pp'])
            self.assertEqual(row['center_only_pct'],b['scale'+suffix]['cross_pct'])
            self.assertEqual(row['width_only_pct'],b['bridge'+suffix]['cross_pct'])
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
            if r['method']=='scale':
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
    def test_crossed_intervals(self):
        mask = np.ones(5,bool)
        bank = {}
        for a,b,c in report.TRIPLES:
            bank[a] = np.array([[0.,1.,-2.,.7,-.8],[1.]*5])
            bank[b] = np.array([[0.,1.,-2.,.8,-.4],[1.]*5])
            bank[c] = np.array([[0.,.4,-.7,1.,1.2],[.75]*5])
        rows = list(study.scores(bank,'XMC2016_block_04','fresh',.5,24,mask))
        with self.assertRaises(ValueError):
            study.combine(rows+rows)
        summaries = study.combine(rows+[dict(r,sample='confirm') for r in rows])
        self.assertEqual(len(summaries),9)
        for r in summaries:
            m = r['method']
            self.assertEqual(r['trials'],10)
            if m in rule.FACTORS:
                self.assertEqual((r['hits'],r['cross_hits']),(6,8))
            else:
                self.assertEqual((r['hits'],r['cross_hits']),(8,4))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_frozen_filter_and_calculation(self):
        study.verify()
        with TemporaryDirectory() as tmp:
            exe = study.rare.build(tmp)
            rows, totals = study.conditional(exe, 'XMC2015', 'fresh', 50)
            self.assertEqual(len(rows), 27)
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
            for m in previous:
                np.testing.assert_array_equal(bank[m],previous[m])
            rng = np.random.default_rng([811,len(y),n,925])
            x = rng.binomial(160, y[ids[:,:n]]/100)
            for stop in set(ns):
                i = np.flatnonzero(ns==stop)[0]
                prefix = [dict(pairs_pct=pairs[ids[i,j]].tolist(), mismatches=int(x[i,j]),
                               triple=[k+1 for k in study.boot.TRIPLES[cols[i,j]]]) for j in range(n)]
                result = cli.calculate(dict(prefix=prefix,continuation_pct=selected[i,n:stop].tolist()),
                                       len(y),t,int(stop))
                self.assertAlmostEqual(result['verification_pct'],bank['scale'][0,i]+y.mean())
                self.assertAlmostEqual(result['width_pp'],2.*bank['scale'][1,i])
                med, features = rule.features(prefix,int(stop),t)
                self.assertEqual(len(features),rule.SIZE)
                for method, model in [('scale_year',panels), ('scale_window','block_04')]:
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
            cmd = [sys.executable,'-BS','src/scale48.py',*args,'--format','json']
            return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
        self.assertEqual(len(json.loads(call('--view','diagnosis','--focus','--method','scale_year').stdout)),14)
        self.assertEqual(len(json.loads(call('--view','rare','--method','scale').stdout)),6)
        self.assertEqual(call('--scope','new-window').returncode,2)
        live = ['--total','143','--target-rmse','.5']
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42').stdout)),48)
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42','--addresses','100').stdout)),3840)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','24').returncode,0)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','36').returncode,2)
