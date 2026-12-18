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
import trim48 as cli
import trim48_method as rule
import trim48_report as report

try:
    import numpy as np
    import trim48_study as study
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Replay(unittest.TestCase):
    def test_history(self):
        rows = report.read('historical')
        self.assertEqual(rows,list(report.historical()))
        self.assertEqual(len(rows),176)
        focus = [r for r in rows if r['focus']]
        self.assertEqual(len(focus),6)
        by_window = {(r['panel'][-2:],r['target'],r['stop']) for r in focus}
        self.assertEqual(by_window,{('04',.5,36),('04',.4,48),('04',.3,48),('04',.2,'all'),
                                    ('04',.2,48),('11',.3,48)})
        self.assertEqual(sum(r['prior14'] for r in rows),14)
        self.assertEqual(sum(r['prior3'] for r in rows),3)
        self.assertEqual(list(report.prev.historical()),report.prev.read('historical'))
        for r in focus:
            self.assertTrue(r['prior14'] and r['panel'].startswith('XMC2016_'))
            self.assertGreater(r['abs_increase_pp'],0)
            self.assertEqual(r['shift']>0,r['panel'].endswith('04'))
            self.assertLess(r['variance_change'],r['mse_change'])
            self.assertLess(r['mse_change'],0)
        for r in rows:
            self.assertAlmostEqual(r['mse_change'],r['bias2_change']+r['variance_change'])
            self.assertAlmostEqual(r['local_rmse']**2-r['local_bias']**2,
                                   r['constant_rmse']**2-r['constant_bias']**2)

    def test_controls(self):
        rows = report.read('ablation')
        self.assertEqual(len(rows),129)
        self.assertEqual(sum(r['focus'] for r in rows),6)
        for r in rows:
            self.assertAlmostEqual(r['local_bias']-r['scale_bias'],
                                   r['offset']+r['stop_change']+r['signal']+r['triple_shape'])
            self.assertAlmostEqual(r['trim_bias']-r['local_bias'],
                                   r['schedule']+r['dispersion']+r['limited']+r['shape']+r['tails']+r['clipped'])
        derived, = [r for r in rows if r['derived']]
        self.assertEqual((derived['panel'],derived['target'],derived['stop']),('XMC2016_block_04',.2,'all'))
        exact = [r for r in rows if r['panel']==derived['panel'] and r['target']==.2 and not r['derived']]
        self.assertEqual(len(exact),3)
        self.assertEqual(sum(r['trials'] for r in exact),derived['trials'])
        for method in ('local','scale','trim'):
            for suffix,power in (('_bias',1),('_rmse',2)):
                key = method+suffix
                expected = sum(r[key]**power*r['trials'] for r in exact)/derived['trials']
                self.assertAlmostEqual(derived[key]**power,expected)

    def test_calibration(self):
        rows = report.read('calibration')
        self.assertEqual(len(rows),528)
        for m,table in rule.FACTORS.items():
            sub = [r for r in rows if r['method']==m]
            self.assertEqual(len(sub),176)
            for n,factor in table.items():
                block = [r for r in sub if r['prefix']==n]
                self.assertEqual(factor,(math.ceil(max(r['new95'] for r in block)*25)+1)/25)
                self.assertEqual(rule.BASELINE[m][n],(math.ceil(max(r['base95'] for r in block)*100)+1)/100)
                for r in block:
                    self.assertEqual(r['factor'],factor)
                    self.assertEqual(r['prefix'],rule.PREFIX[r['target']])
                    self.assertEqual(r['trials']==18000,r['target']==.5 and r['stop']==48)
                    self.assertAlmostEqual(100*(1-(r['old_under']+r['old_over'])/r['trials']),r['previous_pct'])

    def test_support_before_measurement(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        a,b,c = [rule.calculate(data,143,.5,24,t) for t in rule.SCOPES]
        prev = rule.old.calculate(data,143,.5,24,'new-window')
        self.assertAlmostEqual(b['verification_pct'],.6*prev['verification_pct']+.4*c['verification_pct'])
        for r in (a,b,c):
            self.assertAlmostEqual(r['width_pp'],2*r['predicted_abs_error_pp']*r['factor'])
            self.assertEqual(prev['records'],r['records'])
        med,x = rule.features(data['prefix'],24,.5)
        self.assertEqual(len(x),96)
        for idx,limit in enumerate(rule.LIMITS):
            self.assertLessEqual(abs(x[84+2*idx]),x[85+2*idx])
            self.assertLessEqual(x[85+2*idx],limit+1e-15)
        with self.assertRaises(ValueError):
            rule.calculate(data,143,.5,24,'invalid')
        with self.assertRaises(ValueError):
            rule.mix(rule.models()['block_04'])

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
                    for field in ('hits','trials','gained','lost','cross_hits','rescaled_hits','wider'):
                        self.assertEqual(a[field]+b[field],r[field])
                    self.assertEqual(r['hits']-ref['hits'],r['gained']-r['lost'])
                    self.assertAlmostEqual(r['bias_delta_pp'],r['bias_pp']-ref['bias_pp'])
                    self.assertAlmostEqual(r['mse_delta'],r['rmse_pp']**2-ref['rmse_pp']**2)
                    for delta,m2,se in [('bias_delta_pp','delta_second_moment','bias_delta_mcse_pp'),
                                        ('mse_delta','mse_second_moment','mse_delta_mcse')]:
                        n = r['trials']
                        second = sum(q[m2]*q['trials'] for q in (a,b))/n
                        self.assertAlmostEqual(r[se],math.sqrt(max(0,second-r[delta]**2)/(n-1)))
                    self.assertAlmostEqual(r['cross_pct'],100*r['cross_hits']/n)
                    self.assertAlmostEqual(r['wider_pct'],100*r['wider']/n)
                    self.assertAlmostEqual(r['rescaled_pct'],100*r['rescaled_hits']/n)
                    method = 'trim'+name[len(name.split('_')[0]):]
                    factor = rule.BASELINE[method][rule.PREFIX[r['target']]]
                    self.assertAlmostEqual(r['rescaled_width_pp'],ref['width_pp']*factor)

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
                    self.assertLess(row['width_pp'],row['rescaled_width_pp'])
                    self.assertGreater(row['wider_pct'],0.)
                    self.assertLess(row['wider_pct'],100.)
                if row['group']=='focus3' and row['method']=='trim_year':
                    self.assertEqual(row['both_vs_scale'],3)
                if row['group']=='focus6' and row['method']=='trim_year':
                    self.assertEqual(row['both'],6)
                if row['group']=='prior22' and row['method']=='trim_window':
                    self.assertEqual(row['both_vs_narrow'],22)
            for group in ('total','focus6'):
                for metric in ('abs_bias_pp','rmse_pp','width_pp'):
                    numbers = {r['method']:r[metric] for r in summary
                               if r['sample']==sample and r['group']==group}
                    self.assertLess(numbers['trim_year'],numbers['local_year'])
                    if group=='total':
                        self.assertLess(numbers['trim'],numbers['local'])
                        self.assertLess(numbers['trim_window'],numbers['local_window'])

        self.assertEqual(len(sets['other8']),8)
        self.assertEqual(len(sets['window04']),5)
        self.assertEqual(len(sets['other170']),170)
        cells = report.cells(main+extra)
        for row in report.read('diagnosis'):
            b = cells[row['panel'],row['target'],row['stop']]
            suffix = row['method'][len('trim'):]
            for label in ('local','narrow','scale','trim'):
                self.assertEqual(row[label+'_bias'],b[label+suffix]['bias_pp'])
            self.assertEqual(row['center_only_pct'],b['trim'+suffix]['cross_pct'])
            self.assertEqual(row['width_only_pct'],b['local'+suffix]['cross_pct'])
        for r in main:
            condition = r['target']==.5 and r['stop']==48
            self.assertEqual(r['source']=='conditional',condition)
            if r['sample']=='pooled' and condition:
                self.assertEqual(r['trials'],180000)
        ordinary = report.cells(report.read('ordinary'))
        for (p,t,stop),bank in report.cells(main).items():
            if stop=='all':
                for field in ('hits','trials'):
                    self.assertEqual(bank['local'][field],
                                     sum(ordinary[p,t,k]['local'][field] for k in (24,36,48)))
        for m in sets['all']+sets['extra']:
            self.assertEqual(m['local']['trials'],1200000)

    def test_acquisition(self):
        bills = report.read('cost')
        self.assertEqual(len(bills),1152)
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method']=='trim':
                self.assertIn(dict(r,method='local'),bills)
        self.assertEqual(list(report.budgets()),report.read('budget'))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_refit_uses_excluded_window_predictors(self):
        for w in study.fit.WINDOWS:
            previous = rule.old.models()[w]
            self.assertEqual(rule.mix(previous),rule.models()[w])
            self.assertNotEqual(rule.models()[w],rule.coefficients('new-window'))
        for m in rule.FACTORS:
            self.assertEqual(len(rule.models()['width'][m]),102)
            for sign in (-1,1):
                x = np.zeros(96)
                x[0] = sign*1e6
                self.assertTrue(.10<=rule.multiplier(m,x,0,0)<=.42)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_crossed_intervals(self):
        mask = np.ones(5,bool)
        bank = {}
        for d,a,b,c in report.QUADS:
            bank[d] = np.array([[0.,1.,-2.,.7,-.8],[1.]*5])
            bank[a] = np.array([[0.,1.,-2.,.7,-.8],[1.]*5])
            bank[b] = np.array([[0.,1.,-2.,.8,-.4],[1.]*5])
            bank[c] = np.array([[0.,.4,-.7,1.,1.2],[.75]*5])
        rows = list(study.scores(bank,'XMC2016_block_04','fresh',.5,24,mask))
        with self.assertRaises(ValueError):
            study.combine(rows+rows)
        summaries = study.combine(rows+[dict(r,sample='confirm') for r in rows])
        self.assertEqual(len(summaries),12)
        for r in summaries:
            m = r['method']
            self.assertEqual(r['trials'],10)
            if m in rule.FACTORS:
                self.assertEqual((r['hits'],r['cross_hits']),(6,8))
            else:
                self.assertEqual((r['hits'],r['cross_hits']),(8,4))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_wider_count_and_rescaled_control(self):
        bank = {}
        for n,b,s,m in report.QUADS:
            bank[n] = bank[b] = np.array([[0.,1.,1.6,2.],[2.]*4])
            bank[s] = np.array([[0.,1.,1.6,2.],[1.5]*4])
            bank[m] = np.array([[0.,1.,1.6,2.],[1.5,.9,1.7,2.]])
        mask = np.array([True,False,True,True])
        rows = list(study.scores(bank,'XMC2016_block_04','fresh',.5,24,mask))
        for r in rows:
            if r['method'] in rule.FACTORS:
                self.assertEqual(r['wider'],2)
                self.assertEqual(r['rescaled_hits'],1)
                self.assertAlmostEqual(r['rescaled_width_pp'],3*rule.BASELINE[r['method']][24])
                self.assertEqual(r['hits'],3)
                self.assertEqual(r['cross_hits'],1)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_frozen_filter_and_calculation(self):
        study.verify()
        with TemporaryDirectory() as tmp:
            exe = study.rare.build(tmp)
            rows, totals = study.conditional(exe, 'XMC2015', 'fresh', 50)
            self.assertEqual(len(rows), 36)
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
            for m in previous.keys() & bank.keys():
                np.testing.assert_allclose(bank[m],previous[m],atol=1e-12,rtol=0.)
            rng = np.random.default_rng([811,len(y),n,925])
            x = rng.binomial(160, y[ids[:,:n]]/100)
            for stop in set(ns):
                i = np.flatnonzero(ns==stop)[0]
                prefix = [dict(pairs_pct=pairs[ids[i,j]].tolist(), mismatches=int(x[i,j]),
                               triple=[k+1 for k in study.boot.TRIPLES[cols[i,j]]]) for j in range(n)]
                result = cli.calculate(dict(prefix=prefix,continuation_pct=selected[i,n:stop].tolist()),
                                       len(y),t,int(stop))
                self.assertAlmostEqual(result['verification_pct'],bank['trim'][0,i]+y.mean())
                self.assertAlmostEqual(result['width_pp'],2.*bank['trim'][1,i])
                med, features = rule.features(prefix,int(stop),t)
                self.assertEqual(len(features),rule.SIZE)
                for method, vec in [('trim_year',rule.fallback()), ('trim_window',rule.models()['block_04'])]:
                    pred = med+np.dot(features,vec)
                    self.assertAlmostEqual(pred, bank[method][0,i]+y.mean())
                    scores = y[ids[i,:n]]
                    iqr = np.diff(np.quantile(scores,[.25,.75]))[0]
                    multiplier = rule.multiplier(method,features,iqr,pred-med)
                    expected = bank['narrow'][1,i]*rule.FACTORS[method][n]*multiplier
                    self.assertAlmostEqual(bank[method][1,i],expected)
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
            cmd = [sys.executable,'-BS','src/trim48.py',*args,'--format','json']
            return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
        self.assertEqual(len(json.loads(call('--view','diagnosis','--focus','--method','trim_year').stdout)),6)
        self.assertEqual(len(json.loads(call('--view','rare','--method','trim').stdout)),6)
        self.assertEqual(call('--scope','new-window').returncode,2)
        live = ['--total','143','--target-rmse','.5']
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42').stdout)),48)
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42','--addresses','100').stdout)),3840)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','24').returncode,0)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','36').returncode,2)
