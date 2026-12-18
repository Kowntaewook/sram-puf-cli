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
import guard48 as cli
import guard48_method as rule
import guard48_report as report

try:
    import numpy as np
    import guard48_study as study
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Replay(unittest.TestCase):
    def test_history(self):
        rows = report.read('historical')
        self.assertEqual(rows,list(report.historical()))
        self.assertEqual(len(rows),176)
        focus, = [r for r in rows if r['focus']]
        self.assertEqual((focus['panel'],focus['target'],focus['stop']),('XMC2015_block_02',.2,'all'))
        self.assertEqual([sum(r[k] for r in rows) for k in ('prior3','prior6','prior14','prior22')],
                         [3,6,14,22])
        self.assertFalse(any(r['prior14'] and r['prior22'] for r in rows))
        prior = [r for r in rows if r['prior22']]
        self.assertEqual(sum(r['year_abs_increase_pp']>0 for r in prior),19)
        self.assertEqual(sum(r['year_mse_change']<0 for r in prior),22)
        ratio = sum(abs(r['year_trim_bias']) for r in prior)/sum(abs(r['year_local_bias']) for r in prior)
        self.assertAlmostEqual(100*(ratio-1),21.38,places=2)
        for scope in ('year_','window_'):
            self.assertLess(focus[scope+'variance_change'],0)
            self.assertGreater(focus[scope+'mse_change'],0)
            for r in rows:
                self.assertAlmostEqual(r[scope+'mse_change'],r[scope+'bias2_change']+r[scope+'variance_change'])
                self.assertAlmostEqual(r[scope+'shift'],r[scope+'trim_bias']-r[scope+'local_bias'])

    def test_controls(self):
        rows = report.read('ablation')
        self.assertEqual(len(rows),133)
        self.assertEqual(sum(r['derived'] for r in rows),5)
        self.assertEqual(sum(r['prior22'] for r in rows),22)
        for r in rows:
            self.assertAlmostEqual(r['trim_bias']-r['local_bias'],
                                   r['schedule']+r['dispersion']+r['limited']+r['shape']+r['tails']+r['clipped'])
        for panel,t,stop in [('XMC2015_block_02',.2,'all'),('XMC2016_block_04',.2,'all'),
                             ('XMC2016_block_11',.3,'early')]:
            pool = [r for r in rows if r['panel']==panel and r['target']==t]
            total, = [r for r in pool if r['stop']==stop]
            exact = [r for r in pool if r['stop'] in ((24,36) if stop=='early' else (24,36,48))]
            self.assertEqual(sum(r['trials'] for r in exact),total['trials'])
            for method in ('local','trim','guard','exclude','uniform','reduced_stop','restored_signal'):
                for suffix,power in (('_bias',1),('_rmse',2)):
                    key = method+suffix
                    expected = sum(r[key]**power*r['trials'] for r in exact)/total['trials']
                    self.assertAlmostEqual(total[key]**power,expected)

    def test_calibration(self):
        rows = report.read('calibration')
        self.assertEqual(len(rows),528)
        for m,table in rule.FACTORS.items():
            sub = [r for r in rows if r['method']==m]
            self.assertEqual(len(sub),176)
            for target,values in table.items():
                block = [r for r in sub if r['target']==target]
                self.assertEqual(len(block),44)
                for i,stop in enumerate((24,36,48)):
                    applicable = [r for r in block if r['stop'] in (stop,'early','all')]
                    for key,field,factor in [('new95','factor',values[i]),
                                             ('base95','baseline',rule.BASELINE[m][target][i])]:
                        def limit(r):
                            extra = 1+2*int(r['trials']<20000)+int(r['trials']<6000)
                            return (math.ceil(100*r[key])+extra)/100
                        self.assertEqual(factor,max(map(limit,applicable)))
                        self.assertTrue(all(r[field+str(stop)]==factor for r in block))
                for r in block:
                    self.assertEqual(r['prefix'],rule.PREFIX[r['target']])
                    self.assertEqual(r['trials']==18000,r['target']==.5 and r['stop']==48)
                    self.assertAlmostEqual(100*(1-(r['old_under']+r['old_over'])/r['trials']),r['previous_pct'])

    def test_support_before_measurement(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        a,b,c = [rule.calculate(data,143,.5,24,t) for t in rule.SCOPES]
        prev = rule.old.old.calculate(data,143,.5,24,'new-window')
        self.assertAlmostEqual(b['verification_pct'],.6*prev['verification_pct']+.4*c['verification_pct'])
        for r in (a,b,c):
            self.assertAlmostEqual(r['width_pp'],2*r['predicted_quantile_pp']*r['factor'])
            self.assertEqual(prev['records'],r['records'])
        self.assertNotEqual(rule.coefficients('known',.5),rule.coefficients('known',.4))
        self.assertEqual(rule.coefficients('new-year',.5),rule.coefficients('new-year',.2))
        with self.assertRaises(ValueError):
            rule.calculate(data,143,.5,24,'invalid')
        with self.assertRaises(ValueError):
            rule.mix(rule.models()['block_04'],rule.fallback())

    def test_paired_means(self):
        z = NormalDist().inv_cdf(1-.05/176)
        for view in ('ordinary','rare','extra'):
            grouped = defaultdict(lambda:defaultdict(dict))
            for r in report.read(view):
                grouped[r['panel'],r['target'],r['stop']][r['method']][r['sample']]=r
                self.assertEqual(r['invalid'],0)
                self.assertEqual(r['under']+r['over']+r['hits'],r['trials'])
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
                    for field in ('hits','trials','gained','lost','cross_hits','rescaled_hits','wider','under','over'):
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
                    method = 'guard'+name[len(name.split('_')[0]):]
                    if r['stop'] in (24,36,48):
                        factor = rule.BASELINE[method][r['target']][(24,36,48).index(r['stop'])]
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
                    # Track the stronger simultaneous diagnostic independently of observed coverage.
                    expected = 175 if (sample,row['method'])==('confirm','guard_window') else 176
                    self.assertEqual(row['simultaneous95'],expected)
                    previous, = [r for r in summary if r['group']=='total' and r['sample']==sample
                                 and r['method']==row['reference']]
                    self.assertLess(row['mean_excess_pp'],previous['mean_excess_pp'])
                    self.assertLess(row['over99'],previous['over99'])
                    self.assertLess(row['width_pp'],row['rescaled_width_pp'])
                    self.assertGreaterEqual(row['rescaled_min'],95)
                    self.assertGreater(row['wider_pct'],0.)
                    self.assertLess(row['wider_pct'],100.)
                if row['group']=='focus3' and row['method']=='guard_year':
                    self.assertEqual(row['both_vs_scale'],3)
                if row['group']=='focus6' and row['method']=='guard_year':
                    self.assertEqual(row['both'],6)
                if row['group']=='prior22' and row['method']=='guard_window':
                    self.assertEqual(row['both_vs_narrow'],22)
                if row['group']=='prior22' and row['method']=='guard_year':
                    self.assertEqual(row['both_vs_local'],22)
                    self.assertEqual(row['both'],21)
                    self.assertEqual(row['rmse_better'],22)
                if row['group']=='prior14' and row['method']=='guard_year':
                    self.assertEqual(row['both_vs_scale'],14)
            for group in ('total','focus6','prior14','prior22','window02'):
                for metric in ('abs_bias_pp','rmse_pp','width_pp'):
                    numbers = {r['method']:r[metric] for r in summary
                               if r['sample']==sample and r['group']==group}
                    self.assertLess(numbers['guard_year'],numbers['trim_year'])
                    if group=='total':
                        self.assertLess(numbers['guard'],numbers['trim'])
                        self.assertLess(numbers['guard_window'],numbers['trim_window'])

        self.assertEqual(len(sets['other8']),8)
        self.assertEqual(len(sets['window04']),5)
        self.assertEqual(len(sets['other170']),170)
        exceptions = [(r['panel'],r['target'],r['stop'],r['sample'],r['method'],r['hits'],r['trials'])
                      for r in main+extra if r['method'] in rule.FACTORS and not r['simultaneous95']]
        self.assertEqual(exceptions,[('XMC2015_block_08',.5,48,'confirm','guard_window',85669,90000)])
        cells = report.cells(main+extra)
        mse_z = NormalDist().inv_cdf(1-.05/(2*176))
        for row in report.read('diagnosis'):
            b = cells[row['panel'],row['target'],row['stop']]
            self.assertEqual(row['prior22'],int(b in sets['prior22']))
            self.assertAlmostEqual(row['mse_gain_upper']-row['mse_gain_lower'],
                                   2*mse_z*row['mse_delta_mcse'])
            self.assertAlmostEqual((row['mse_gain_upper']+row['mse_gain_lower'])/2,
                                   row['trim_rmse']**2-row['guard_rmse']**2)
            suffix = row['method'][len('guard'):]
            for label in ('local','narrow','scale','trim','guard'):
                self.assertEqual(row[label+'_bias'],b[label+suffix]['bias_pp'])
            self.assertEqual(row['center_only_pct'],b['guard'+suffix]['cross_pct'])
            self.assertEqual(row['width_only_pct'],b['trim'+suffix]['cross_pct'])
        for r in main:
            condition = r['target']==.5 and r['stop']==48
            self.assertEqual(r['source']=='conditional',condition)
            if r['sample']=='pooled' and condition:
                self.assertEqual(r['trials'],180000)
        ordinary = report.cells(report.read('ordinary'))
        for (p,t,stop),bank in report.cells(main).items():
            if stop=='all':
                for method in rule.FACTORS:
                    exact = [ordinary[p,t,k][method] for k in (24,36,48)]
                    for field in ('hits','trials','under','over','rescaled_hits'):
                        self.assertEqual(bank[method][field],sum(r[field] for r in exact))
                    for field in ('width_pp','rescaled_width_pp'):
                        self.assertAlmostEqual(bank[method][field],
                            sum(r[field]*r['trials'] for r in exact)/bank[method]['trials'])
        for m in sets['all']+sets['extra']:
            self.assertEqual(m['guard']['trials'],1200000)

    def test_acquisition(self):
        bills = report.read('cost')
        self.assertEqual(len(bills),1152)
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method']=='guard':
                self.assertIn(dict(r,method='trim'),bills)
        self.assertEqual(list(report.budgets()),report.read('budget'))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_refit_uses_excluded_window_predictors(self):
        for w in study.fit.WINDOWS:
            previous = rule.old.old.models()[w]
            self.assertEqual(rule.mix(previous,rule.fallback()),rule.models()[w])
            self.assertNotEqual(rule.models()[w],rule.coefficients('new-window',.5))
        for m in rule.FACTORS:
            self.assertEqual(len(rule.models()['width'][m]),102)
            for sign in (-1,1):
                x = np.zeros(96)
                x[0] = sign*1e6
                self.assertTrue(.15<=rule.multiplier(m,x,0,0)<=1.)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_crossed_intervals(self):
        mask = np.ones(5,bool)
        bank = {}
        for d,a,h,b,c in report.FAMILIES:
            bank[d] = bank[h] = np.array([[0.,1.,-2.,.7,-.8],[1.]*5])
            bank[a] = np.array([[0.,1.,-2.,.7,-.8],[1.]*5])
            bank[b] = np.array([[0.,1.,-2.,.8,-.4],[1.]*5])
            bank[c] = np.array([[0.,.4,-.7,1.,1.2],[.75]*5])
        rows = list(study.scores(bank,'XMC2016_block_04','fresh',.5,24,mask,np.full(len(mask),24)))
        with self.assertRaises(ValueError):
            study.combine(rows+rows)
        summaries = study.combine(rows+[dict(r,sample='confirm') for r in rows])
        self.assertEqual(len(summaries),15)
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
        for n,b,h,s,m in report.FAMILIES:
            bank[n] = bank[h] = bank[b] = np.array([[0.,1.,1.6,2.],[2.]*4])
            bank[s] = np.array([[0.,1.,1.6,2.],[1.5]*4])
            bank[m] = np.array([[0.,1.,1.6,2.],[1.5,.9,1.7,2.]])
        mask = np.array([True,False,True,True])
        rows = list(study.scores(bank,'XMC2016_block_04','fresh',.5,24,mask,np.full(len(mask),24)))
        for r in rows:
            if r['method'] in rule.FACTORS:
                self.assertEqual(r['wider'],2)
                self.assertEqual(r['rescaled_hits'],1)
                self.assertAlmostEqual(r['rescaled_width_pp'],3*rule.BASELINE[r['method']][.5][0])
                self.assertEqual(r['hits'],3)
                self.assertEqual(r['cross_hits'],1)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_frozen_filter_and_calculation(self):
        study.verify()
        with TemporaryDirectory() as tmp:
            exe = study.rare.build(tmp)
            rows, totals = study.conditional(exe, 'XMC2015', 'fresh', 50)
            self.assertEqual(len(rows), 45)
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
            args = y,ids,selected,var,panels,'block_04',t,ns
            for fast,original in zip(study.design(*args),study.fit.design(*args),strict=True):
                np.testing.assert_allclose(fast,original,atol=1e-12,rtol=1e-12)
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
                self.assertAlmostEqual(result['verification_pct'],bank['guard'][0,i]+y.mean())
                self.assertAlmostEqual(result['width_pp'],2.*bank['guard'][1,i])
                med, features = rule.features(prefix,int(stop),t)
                self.assertEqual(len(features),rule.SIZE)
                for method, vec in [('guard_year',rule.fallback()), ('guard_window',rule.models()['block_04'])]:
                    pred = med+np.dot(features,vec)
                    self.assertAlmostEqual(pred, bank[method][0,i]+y.mean())
                    scores = y[ids[i,:n]]
                    iqr = np.diff(np.quantile(scores,[.25,.75]))[0]
                    multiplier = rule.multiplier(method,features,iqr,pred-med)
                    expected = bank['narrow'][1,i]*rule.FACTORS[method][t][(24,36,48).index(stop)]*multiplier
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
            cmd = [sys.executable,'-BS','src/guard48.py',*args,'--format','json']
            return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
        self.assertEqual(len(json.loads(call('--view','diagnosis','--focus','--method','guard_year').stdout)),1)
        for view in ('historical','diagnosis','ablation'):
            filters = ['--method','guard_year'] if view=='diagnosis' else []
            rows = json.loads(call('--view',view,'--group','prior22',*filters).stdout)
            self.assertEqual(len(rows),22)
            self.assertEqual(sum(r['stop']=='early' for r in rows),1)
            self.assertTrue(all(r['prior22'] and not r['focus'] for r in rows))
        self.assertEqual(len(json.loads(call('--view','rare','--method','guard').stdout)),6)
        self.assertEqual(call('--scope','new-window').returncode,2)
        live = ['--total','143','--target-rmse','.5']
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42').stdout)),48)
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42','--addresses','100').stdout)),3840)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','24').returncode,0)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','36').returncode,2)
