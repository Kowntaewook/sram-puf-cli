"""Paired XMC replay, transfer isolation, pilot diagnosis and live calculator."""
import json
import math
from pathlib import Path
from statistics import fmean, NormalDist
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import fold48 as cli
import fold48_buffer as buffered
import fold48_method as rule
import fold48_report as report
import interval_method as ci

try:
    import numpy as np
    import fold48_audit as audit
    import fold48_fit as fit
    import fold48_study as study
    import fold48_followup as follow
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


class Development(unittest.TestCase):
    def test_seven(self):
        rows = list(report.historical())
        focus = [r for r in rows if r['focus']]
        self.assertEqual(len(rows),176)
        self.assertEqual(len(focus),7)
        self.assertEqual({(r['panel'][3:7],r['panel'][-2:],r['target'],r['stop']) for r in focus},
                         {('2015','08',.5,24),('2015','09',.4,'all'),('2015','11',.5,48),
                          ('2016','08',.2,36),('2016','08',.2,48),('2016','09',.2,'all'),
                          ('2016','11',.4,24)})
        self.assertEqual(sum(r['development_increase']>0 for r in focus),4)
        self.assertEqual(sum(r['increase_lower_pp']>0 for r in focus),2)
        for r in rows:
            self.assertAlmostEqual(abs(r['guard_bias'])-abs(r['trim_bias']),r['abs_increase_pp'])
            self.assertLessEqual(r['increase_lower_pp'],r['abs_increase_pp'])
            self.assertGreaterEqual(r['increase_upper_pp'],r['abs_increase_pp'])

    def test_paired_bounds(self):
        # Recover the sum standard error from raw paired values, including sign changes.
        z = NormalDist().inv_cdf(1-.05/(4*176))
        def se(x):
            return math.sqrt(sum((v-fmean(x))**2 for v in x)/(len(x)*(len(x)-1)))
        def fields(x):
            return dict(trials=len(x),bias_pp=fmean(x),rmse_pp=math.sqrt(fmean(v*v for v in x)))
        before = [-.07,.3,-.08,.14,.07]
        for after in ([.1,.2,.0,.06,.02],before,[-x for x in before]):
            plus = [x+y for x,y in zip(before,after)]
            minus = [x-y for x,y in zip(before,after)]
            a,b = fields(before),fields(after)
            b['bias_delta_mcse_pp'] = se(minus)
            low,high = report.bounds(a,b)
            for i in (-1,0,1):
                for j in (-1,0,1):
                    x,y = fmean(plus)+i*z*se(plus),fmean(minus)+j*z*se(minus)
                    delta = (abs(x+y)-abs(x-y))/2
                    self.assertLessEqual(low,delta+1e-12)
                    self.assertGreaterEqual(high,delta-1e-12)

    def test_ablation_and_direction(self):
        rows = report.read('ablation')
        self.assertEqual(len(rows),128)
        old = {(r['panel'],r['target'],r['stop']):r for r in report.prev.read('ablation')}
        for r in rows:
            a = old[r['panel'],r['target'],r['stop']]
            self.assertFalse(r['panel'].startswith(r['source']))
            for field in ('bias','rmse'):
                self.assertAlmostEqual(r['legacy_'+field],a['exclude_'+field])
                self.assertAlmostEqual(r['guard_'+field],a['guard_'+field])
            diff = sum(r[k] for k in ('schedule','location','triple','profile','residual','bounded'))
            self.assertAlmostEqual(diff,r['guard_bias']-r['trim_bias'])
        for panel in rule.PANELS:
            block = [r for r in rows if r['panel'].startswith(panel)]
            self.assertEqual(len(block),64)
            for field in ('bias','rmse'):
                self.assertLess(fmean(abs(r['small_'+field]) for r in block),
                                fmean(abs(r['legacy_'+field]) for r in block))
        shifts = report.read('shift')
        self.assertEqual(len(shifts),4)
        for r in shifts:
            self.assertEqual((r['rank'],r['reduced_rank']),(60,5))
            self.assertTrue(r['test_min']>r['train_max'] or r['test_max']<r['train_min'])
            if r['term']==62:
                self.assertLess(r['new_coefficient'],0)
                self.assertGreater(r['old_coefficient'],0)

    @unittest.skipIf(np is None,'NumPy required')
    def test_exclusion(self):
        # A large perturbation of the other year must leave coefficients and radii unchanged.
        rows = report.read('calibration')
        self.assertEqual(audit.thresholds(rows),(rule.FACTORS,rule.RADII))
        rng = np.random.default_rng(364)
        stats = {}
        for p in rule.PANELS:
            for j in range(64):
                x = rng.normal(size=(30,97))
                x[:,1] = 1.
                stats[p+'_block_04',.2,j] = x.T@x
        for p in rule.PANELS:
            only = {k:v for k,v in stats.items() if k[0].startswith(p)}
            for variant in ('small','uniform'):
                b = fit.source_fit(stats,p,variant)
                self.assertEqual(b,fit.source_fit(only,p,variant))
                if variant=='small':
                    self.assertEqual([j for j,v in enumerate(b,1) if v],[1,17,62,89,90])
            changed = [r if r['panel'].startswith(p) else dict(r,small98=500.) for r in rows]
            self.assertEqual(audit.source_width(changed,p),rule.RADII[p])
            with self.assertRaises(ValueError):
                fit.source_fit({},p,'small')
        with self.assertRaises(ValueError):
            audit.thresholds(rows[:-1]+[rows[0]])

    def test_radius_uses_training_year_only(self):
        rows = report.read('calibration')
        self.assertEqual(len(rows),176)
        for p in rule.PANELS:
            for t in rule.PREFIX:
                block = [r for r in rows if r['target']==t and r['panel'].startswith(p)]
                self.assertEqual(len(block),22)
                for m in ('small','legacy','uniform'):
                    self.assertEqual(rule.RADII[p][m][t],math.ceil(max(r[m+'98'] for r in block)*200)/200)
        self.assertEqual(sum(r['trials']==18000 for r in rows),6)


class Live(unittest.TestCase):
    @unittest.skipIf(np is None,'NumPy required')
    def test_old_controls_and_live_paths(self):
        study.verify()
        self.assertEqual(study.GROUPS,report.FAMILIES)
        for panel in rule.PANELS:
            source, = [p for p in rule.PANELS if p!=panel]
            if panel=='XMC2015':
                ids,cols,_ = study.old.study.fit.draw15(811,350)
            else:
                ids,cols = study.budget.draw(panel,811,350)
            w = 'block_04'
            f,x,v,stops = study.assignments(panel,w,ids,cols)
            with np.load(study.boot.DATA/(panel.lower()+'.npz')) as archive:
                raw = archive['counts'][:,archive['windows'].tolist().index(w)].astype(float)
                pairs = raw*100/study.boot.metadata(panel)['bits']
            for t,ns in stops.items():
                n = rule.PREFIX[t]
                args = panel,w,f,ids,x,v,t,ns
                bank = study.intervals(*args)
                fast = follow.error(panel,w,f,ids,x,v,n,source)
                np.testing.assert_allclose(fast,bank['fold_excluded'][0],atol=1e-12,rtol=0)
                original = study.prev.intervals(*args)
                for m in original.keys() & bank.keys():
                    np.testing.assert_allclose(bank[m],original[m],atol=1e-12,rtol=0)
                for stop in set(ns):
                    i = np.flatnonzero(ns==stop)[0]
                    prefix = [dict(pairs_pct=pairs[ids[i,j]].tolist(),mismatches=0,
                                   triple=[k+1 for k in study.boot.TRIPLES[cols[i,j]]]) for j in range(n)]
                    data = dict(prefix=prefix,continuation_pct=x[i,n:stop].tolist())
                    for year,name in ((None,'fold_year'),(source,'fold_excluded')):
                        live = cli.original(data,len(f),t,int(stop),year)
                        self.assertAlmostEqual(live['verification_pct'],bank[name][0,i]+f.mean())
                        self.assertAlmostEqual(live['width_pp'],2*bank[name][1,i])
                        self.assertEqual(live['records'],9*n+3*max(0,stop-n))
                        self.assertEqual(live['training'],year or 'both')
                        revised = cli.calculate(data,len(f),t,int(stop),year)
                        for field in ('verification_pct','stop','records','union_boards','training'):
                            self.assertEqual(live[field],revised[field])
                        delta = .01 if year and t==.2 else 0.
                        self.assertAlmostEqual(revised['width_pp'],live['width_pp']+delta)
                        if year:
                            self.assertAlmostEqual(live['width_pp'],2*rule.RADII[year]['small'][t])

    def test_plan(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        plan = cli.plan(143,.5,42)
        self.assertEqual(len({r['board'] for r in plan}),48)
        self.assertEqual(sum(r['draws'] for r in plan),24*160)
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,24,'bad')
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,48,'XMC2015')
        for source in (None,*rule.PANELS):
            a = cli.calculate(data,143,.5,24,source)
            self.assertEqual(a['union_boards'],24)
        data['prefix'][-1]['triple'] = data['prefix'][0]['triple']
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,24)


class Replay(unittest.TestCase):
    def test_paired_counts(self):
        for view in ('ordinary','rare','extra'):
            rows = report.read(view)
            by = {(r['panel'],r['target'],r['stop'],r['method'],r['sample']):r for r in rows}
            self.assertEqual(len(by),len(rows))
            for r in rows:
                m = r['method']
                key = r['panel'],r['target'],r['stop']
                ref = by[key+(report.REFERENCE[m],r['sample'])]
                self.assertEqual(r['invalid'],0)
                self.assertEqual(r['under']+r['over']+r['hits'],r['trials'])
                self.assertEqual(r['hits']-ref['hits'],r['gained']-r['lost'])
                self.assertAlmostEqual(r['bias_delta_pp'],r['bias_pp']-ref['bias_pp'])
                self.assertAlmostEqual(r['mse_delta'],r['rmse_pp']**2-ref['rmse_pp']**2)
                self.assertEqual(r['near'],ci.coverage(r['hits'],r['trials'])['near'])
                z = NormalDist().inv_cdf(1-.05/176)
                self.assertEqual(r['simultaneous95'],
                                 int(r['hits']-.95*r['trials']>=z*math.sqrt(.95*.05*r['trials'])))
                if r['sample']=='pooled':
                    parts = [by[key+(m,s)] for s in ('fresh','confirm')]
                    for k in ('trials','hits','under','over','gained','lost','wider','cross_hits'):
                        self.assertEqual(r[k],sum(p[k] for p in parts))
                    for delta,m2,se in [('bias_delta_pp','delta_second_moment','bias_delta_mcse_pp'),
                                        ('mse_delta','mse_second_moment','mse_delta_mcse')]:
                        n = r['trials']
                        second = sum(q[m2]*q['trials'] for q in parts)/n
                        self.assertAlmostEqual(r[se],math.sqrt(max(0,second-r[delta]**2)/(n-1)))

    def test_replay_population(self):
        main = report.read('xmc')
        self.assertEqual(main,list(report.primary()))
        ordinary = report.cells(report.read('ordinary'))
        for (p,t,k),bank in report.cells(main).items():
            self.assertEqual(set(bank),set(report.METHODS))
            for m,r in bank.items():
                if t==.5 and k==48:
                    self.assertEqual(r['source'],'conditional')
                    self.assertEqual(r['trials'],180000)
                else:
                    self.assertEqual(r['source'],'ordinary')
                if k=='all':
                    self.assertEqual(r['trials'],1200000)
                    for field in ('hits','trials','under','over'):
                        self.assertEqual(r[field],sum(ordinary[p,t,j][m][field] for j in (24,36,48)))
        for r in report.read('extra'):
            self.assertEqual(r['stop'],'all')
            self.assertEqual(r['trials'],1200000 if r['sample']=='pooled' else 600000)
        self.assertEqual(sum(r['retained'] for r in report.read('proposals')),1080000)

    def test_reporting(self):
        self.assertEqual(list(report.historical()),report.read('historical'))
        main,extra = report.read('xmc'),report.read('extra')
        sets = {s:report.groups(main,extra,s) for s in ('fresh','confirm','pooled')}
        d = list(report.diagnosis(sets['pooled']))
        self.assertEqual(d,report.read('diagnosis'))
        self.assertEqual(len(d),352)
        for r in d:
            if r['method']=='fold_excluded':
                self.assertFalse(r['panel'].startswith(r['training']))
                self.assertIn(r['training'],rule.PANELS)
                self.assertAlmostEqual(r['width_pp'],2*rule.RADII[r['training']]['small'][r['target']])
            else:
                self.assertEqual(r['training'],'both')
            self.assertLessEqual(r['gain_lower_pp'],r['abs_gain_pp']+1e-14)
            self.assertGreaterEqual(r['gain_upper_pp'],r['abs_gain_pp']-1e-14)
        summary = [r for s,v in sets.items() for r in report.summary(v,s)]
        self.assertEqual(summary,report.read('summary'))
        for name,count in report.COUNTS.items():
            self.assertEqual(len(sets['pooled'][name]),count)
        def key(row):
            return row['panel'],row['target'],row['stop']
        expected = {key(r) for r in report.read('ablation')}
        for grouped in sets.values():
            self.assertEqual({key(b['fold_excluded']) for b in grouped['core128']},expected)
        with self.assertRaises(ValueError):
            report.groups(main,extra+extra)
        with self.assertRaises(ValueError):
            report.groups(main,[])

    def test_primary_goals(self):
        rows = {(r['group'],r['method']):r for r in report.read('summary') if r['sample']=='pooled'}
        # The first transfer run missed. Keep it in the record and apply the same
        # all-cell criterion to the amended radius on a separate pair of streams.
        self.assertEqual(rows['total','fold_excluded']['observed95'],175)
        self.assertEqual(rows['total','fold_year']['observed95'],176)
        revised = [r for r in report.read('followup') if r['sample']=='pooled']
        self.assertEqual(sum(r['coverage_pct']>=95 for r in revised),176)
        for ref,candidate in (('guard_year','fold_year'),('legacy_excluded','fold_excluded')):
            for group in ('seven','total'):
                for metric in ('abs_bias_pp','rmse_pp'):
                    self.assertLess(rows[group,candidate][metric],rows[group,ref][metric])

    def test_followup(self):
        def key(r):
            return r['panel'],r['target'],r['stop']
        original = {key(r):r for r in report.read('diagnosis') if r['method']=='fold_excluded'}
        trigger = ('XMC2015_block_02',.2,'all')
        self.assertEqual([k for k,r in original.items() if r['coverage_pct']<95],[trigger])
        r = original[trigger]
        self.assertEqual((r['over'],r['under'],r['trials']),(60625,4,1200000))
        rows = report.read('followup')
        self.assertEqual(len(rows),528)
        by = {(r['sample'],key(r)):r for r in rows}
        z = NormalDist().inv_cdf(1-.05/176)
        for sample in ('first','second','pooled'):
            block = [r for r in rows if r['sample']==sample]
            self.assertEqual({key(r) for r in block},set(original))
            self.assertAlmostEqual(fmean(r['width_pp'] for r in block),.3875)
            self.assertEqual(sum(r['width_pp']>r['base_width_pp'] for r in block),44)
            for r in block:
                p,t,k = key(r)
                self.assertFalse(p.startswith(r['training']))
                self.assertEqual(2*buffered.radius(r['training'],t),r['width_pp'])
                self.assertAlmostEqual(r['width_pp']-r['base_width_pp'],.01 if t==.2 else 0)
                self.assertGreaterEqual(r['hits'],r['base_hits'])
                if t!=.2:
                    self.assertEqual(r['hits'],r['base_hits'])
                n = r['trials']
                self.assertEqual(n,r['hits']+r['over']+r['under'])
                self.assertAlmostEqual(r['coverage_pct'],100*r['hits']/n)
                self.assertEqual(r['simultaneous_low_pct']>=95,
                                 r['hits']-.95*n>=z*math.sqrt(.95*.05*n))
                if k=='all' or (k==48 and t==.5):
                    expected = 600000 if k=='all' else 90000
                    self.assertEqual(n,expected*(2 if sample=='pooled' else 1))
                if sample=='pooled':
                    parts = [by[s,key(r)] for s in ('first','second')]
                    for field in ('trials','hits','base_hits','under','over'):
                        self.assertEqual(r[field],sum(q[field] for q in parts))
                    for field,power in [('bias_pp',1),('rmse_pp',2)]:
                        mean = sum(q[field]**power*q['trials'] for q in parts)/n
                        self.assertAlmostEqual(mean,r[field]**power)

    def test_cost(self):
        bills = report.read('cost')
        self.assertEqual(len(bills),1440)
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method'].startswith('fold_'):
                self.assertIn(dict(r,method='guard_year'),bills)
        self.assertEqual(list(report.budgets()),report.read('budget'))

    def test_cli_standard_library(self):
        def call(*args):
            cmd = [sys.executable,'-BS','src/fold48.py',*args,'--format','json']
            return subprocess.run(cmd,cwd=ROOT,text=True,capture_output=True)
        for view in ('historical','diagnosis','ablation'):
            filters = ['--method','fold_year'] if view=='diagnosis' else []
            rows = json.loads(call('--view',view,'--focus',*filters).stdout)
            self.assertEqual(len(rows),7)
        self.assertEqual(call('--source','XMC2016').returncode,2)
        self.assertEqual(call('--original-radius').returncode,2)
        self.assertEqual(len(json.loads(call('--view','followup','--sample','second').stdout)),176)
        args = ['--input','examples/center48.json','--total','143','--target-rmse','.5','--stop','24']
        for source in rule.PANELS:
            row, = json.loads(call(*args,'--source',source).stdout)
            self.assertEqual(row['training'],source)
            self.assertEqual(row['method'],'fold_buffered')
            old, = json.loads(call(*args,'--source',source,'--original-radius').stdout)
            self.assertEqual(old['method'],'fold_excluded')
        self.assertEqual(call(*args,'--source','XMC2017').returncode,2)
