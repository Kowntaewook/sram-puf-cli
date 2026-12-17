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
import interval_method as ci
import tail48 as cli
import tail48_method as rule
import tail48_report as report

try:
    import numpy as np
    import tail48_study as study
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Replay(unittest.TestCase):
    def test_pairing(self):
        for view in ('ordinary', 'rare', 'extra'):
            groups = defaultdict(lambda: defaultdict(dict))
            for r in report.read(view):
                groups[r['panel'],r['target'],r['stop']][r['method']][r['sample']] = r
                self.assertEqual(r['near'], ci.coverage(r['hits'],r['trials'])['near'])
                self.assertEqual(r['invalid'], 0)
            for methods in groups.values():
                ref = methods['weighted']['pooled']
                for name, samples in methods.items():
                    total = samples['pooled']
                    a, b = samples['fresh'], samples['confirm']
                    for field in ('hits','trials','gained','lost','tail_trials','tail_misses'):
                        self.assertEqual(total[field], a[field]+b[field])
                    self.assertEqual(total['hits']-ref['hits'], total['gained']-total['lost'])
                    self.assertEqual(total['width_pp'], ref['width_pp'])
                    self.assertEqual(total['tail_trials'], ref['tail_trials'])
                    self.assertAlmostEqual(total['bias_delta_pp'], total['bias_pp']-ref['bias_pp'])
                    n = total['trials']
                    second = sum(r['trials']*r['delta_second_moment'] for r in (a,b))/n
                    self.assertAlmostEqual(total['bias_delta_mcse_pp'],
                                           math.sqrt(max(0,second-total['bias_delta_pp']**2)/(n-1)))
                # Ablations change disjoint subsets, including in the conditional sampler.
                inner, outer, both = [methods[m]['pooled'] for m in ('core','tail','adjusted')]
                for k in ('gained','lost','bias_delta_pp','delta_second_moment'):
                    self.assertAlmostEqual(both[k], inner[k]+outer[k])
                self.assertEqual(inner['tail_misses'], ref['tail_misses'])
                self.assertEqual(outer['tail_misses'], both['tail_misses'])

    def test_historical_cells(self):
        diagnosis = report.read('diagnosis')
        key = lambda r: (r['panel'],r['target'],r['stop'])
        main = report.cells(report.historical.read('xmc'))
        extra = report.cells(report.historical.read('extra'))
        bad = {k for k,m in main.items() if k[2] in (24,36,48)
               and abs(m['weighted']['bias_pp']) > abs(m['balanced']['bias_pp'])}
        misses = {k for k,m in extra.items() if not m['weighted']['near']}
        self.assertEqual((len(bad),len(misses)),(17,10))
        self.assertEqual({key(r) for r in diagnosis if r['focus']},bad | misses)
        for r in diagnosis:
            self.assertAlmostEqual(r['abs_gain_pp'], abs(r['weighted_bias'])-abs(r['adjusted_bias']))
            self.assertAlmostEqual(r['weighted_bias']+r['core_delta_pp']+r['tail_delta_pp'],
                                   r['adjusted_bias'])
            if key(r) in bad:
                self.assertGreater(r['gain_lower_pp'], 0)
            if key(r) in misses:
                self.assertEqual(r['near'], 1)
        sets = report.groups(report.read('xmc'), report.read('extra'))
        self.assertEqual(list(report.diagnosis(sets)), diagnosis)
        self.assertEqual(list(report.summary(sets)), report.read('summary'))
        for group in ('stops','all','early'):
            for m in sets[group]:
                self.assertLess(abs(m['adjusted']['bias_pp']),abs(m['balanced']['bias_pp']))

    def test_conditional_decisions(self):
        self.assertEqual(list(report.primary()), report.read('xmc'))
        ordinary = report.cells(report.read('ordinary'))
        primary = report.cells(report.read('xmc'))
        self.assertEqual(len(primary),120)
        for (panel,t,stop), bank in primary.items():
            r = bank['adjusted']
            self.assertEqual(r['near'],1)
            if (t,stop) == (.5,48):
                self.assertEqual((r['source'],r['trials']),('conditional',180000))
            else:
                self.assertEqual(r,dict(ordinary[panel,t,stop]['adjusted'],source='ordinary'))
            if stop == 'all':
                self.assertEqual(r['trials'],2400000)
                for field in ('trials','hits'):
                    self.assertEqual(r[field],sum(ordinary[panel,t,k]['adjusted'][field]
                                                 for k in (24,36,48)))
        self.assertEqual(sum(not m['adjusted']['near'] for m in ordinary.values()),4)
        additional = report.cells(report.read('extra'))
        self.assertEqual(len(additional),56)
        for m in additional.values():
            self.assertEqual(m['adjusted']['trials'],2400000)
            self.assertEqual(m['adjusted']['near'],1)

    def test_invoices(self):
        bills = report.read('cost')
        self.assertEqual(len(bills),1152)
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method']=='adjusted':
                self.assertIn(dict(r,method='weighted'),bills)
                self.assertIn(dict(r,method='balanced'),bills)
        self.assertEqual(list(report.budgets()),report.read('budget'))

    def test_median_probability(self):
        from itertools import combinations
        from statistics import median
        frame = [1., 3., 3., 3.5, 3.7, 4., 5., 5.]
        for n in (2,4,6,8):
            samples = list(combinations(frame,n))
            expected = 100*sum(median(s)>3.6 for s in samples)/len(samples)
            self.assertAlmostEqual(report.median_rate(frame,n), expected)

    @unittest.skipIf(np is None, 'NumPy required')
    def test_frozen_filter_and_calculation(self):
        study.verify()
        self.assertEqual(list(report.levels()),report.read('levels'))
        with TemporaryDirectory() as tmp:
            exe = study.rare.build(tmp)
            rows, totals = study.conditional(exe, 'XMC2015', 'fresh', 50)
            self.assertEqual(len(rows), 15)
            self.assertTrue(all(r['retained']==50 for r in totals))
        panels = 'XMC2016'
        ids, cols = study.budget.draw(panels, 811, 300)
        y, selected, var, stops = study.assignments(panels, 'block_04', ids, cols)
        with np.load(study.boot.DATA/'xmc2016.npz') as archive:
            data = archive['counts'][:,archive['windows'].tolist().index('block_04')].astype(float)
            pairs = data*100/study.boot.metadata(panels)['bits']
        for t, ns in stops.items():
            n = rule.old.old.base.prefix(len(y), t)
            bank, (outside, _, _) = study.intervals(y, ids, selected, var, 811, t, ns)
            previous = study.previous.intervals(y, ids, selected, var, 811, t, ns)
            for m in ('balanced','weighted'):
                np.testing.assert_array_equal(bank[m],previous[m])
            rng = np.random.default_rng([811,len(y),n,925])
            x = rng.binomial(160, y[ids[:,:n]]/100)
            for stop, outer in set(zip(ns, outside)):
                i = np.flatnonzero((ns==stop) & (outside==outer))[0]
                prefix = [dict(pairs_pct=pairs[ids[i,j]].tolist(), mismatches=int(x[i,j]),
                               triple=[k+1 for k in study.boot.TRIPLES[cols[i,j]]]) for j in range(n)]
                result = cli.calculate(dict(prefix=prefix,continuation_pct=selected[i,n:stop].tolist()),
                                       len(y),t,int(stop))
                self.assertAlmostEqual(result['verification_pct'],bank['adjusted'][0,i]+y.mean())
                self.assertAlmostEqual(result['width_pp'],2*bank['balanced'][1,i])
                self.assertEqual(result['records'],9*n+3*max(0,stop-n))


class Live(unittest.TestCase):
    def test_planning_and_stop_checks(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        expected = rule.old.schedule(143,.5,42)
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

    def test_disjoint_branches(self):
        def shifts(e, stop=24, t=.5, signal=.12):
            return rule.adjustments(t,stop,3.4,3.5+signal,3.5,1.,e,0.,3.,0.)
        self.assertAlmostEqual(shifts(.75)[0], .7*.12+.009-.08)
        self.assertEqual(shifts(-.75)[1],0.)
        self.assertEqual(shifts(-.751)[0],0.)
        self.assertAlmostEqual(shifts(.751)[1],.018)
        self.assertAlmostEqual(shifts(0.,48)[0],-.04)
        self.assertAlmostEqual(shifts(0.,36,.4)[0], .7*.12-.045-.08)
        self.assertEqual(shifts(0.,signal=5), (0.,0.))
        self.assertEqual(rule.clip(-2.,-.7,1.),-.7)

    def test_cli_without_site_packages(self):
        def call(*args):
            cmd = [sys.executable,'-BS','src/tail48.py',*args,'--format','json']
            return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
        self.assertEqual(len(json.loads(call('--view','diagnosis','--focus').stdout)),27)
        self.assertEqual(len(json.loads(call('--view','rare','--method','adjusted').stdout)),6)
        live = ['--total','143','--target-rmse','.5']
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42').stdout)),48)
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42','--addresses','100').stdout)),3840)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','24').returncode,0)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','36').returncode,2)
