"""Regression and consistency checks for the pre-specified coverage experiment."""
from collections import Counter
import json
import math
from pathlib import Path
import random
from statistics import stdev
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

import boot
import interval_method as ci
import interval_report as report
import interval_study as study
import intervals as cli
import relative
import taltech


class Methods(unittest.TestCase):
    def test_finite_rank_and_fallback(self):
        with self.assertRaises(ValueError):
            ci.rank95(list(range(18)))
        self.assertEqual(ci.rank95(list(range(19))),18)
        self.assertEqual(ci.rank95(list(range(1000,0,-1))),951)
        tab = {('residual',.4,n):dict(trials=m,q=q)
               for n,m,q in [(0,2000,.6),(24,999,None),(36,1000,.3)]}
        self.assertEqual(ci.radius('by_stop',24,.2,.4,tab),(.6,'fallback'))
        self.assertEqual(ci.radius('by_stop',36,.2,.4,tab),(.3,'36'))
        self.assertEqual(ci.radius('pooled',36,.2,.4,tab),(.6,'pooled'))

    def test_wilson_and_practical_tolerance(self):
        self.assertEqual(ci.wilson(0,1)[0],0)
        self.assertEqual(ci.wilson(1,1)[1],100)
        self.assertAlmostEqual(ci.wilson(2,2)[0],34.23802,places=4)
        for pair in ((0,0),(2,1),(-1,2)):
            with self.assertRaises(ValueError):
                ci.wilson(*pair)
        self.assertEqual(ci.coverage(19,20)['status'],'compatible')
        self.assertFalse(ci.coverage(19,20)['near'])
        self.assertEqual(ci.coverage(95250,100000)['status'],'above')
        self.assertTrue(ci.coverage(95250,100000)['near'])

    def test_inclusive_endpoints_sides_and_pairs(self):
        a,b = report.Cell(),report.Cell()
        a.add(-1,1,'fallback',False,.5)
        a.add(1,1,'normal',True,1)
        b.add(-1.1,1,'normal',True,1.2)
        self.assertIsNone(b.report()['paired_mcse_pp'])
        b.add(1.1,1,'normal',False,.9)
        r = a.merge(b).report()
        self.assertEqual((r['hits'],r['estimate_low_pct'],r['estimate_high_pct']),(2,25,25))
        self.assertEqual((r['gained'],r['lost'],r['fallback'],r['delta_pp']),(1,1,1,0))
        self.assertAlmostEqual(r['paired_mcse_pp'],100/math.sqrt(6))

    def test_matched_mixture_includes_estimated_weights(self):
        out = report.mixture(Counter({(24,(1,0,0)):2,(36,(0,1,0)):1}))
        self.assertEqual(out['adaptive_pct'],100)
        self.assertAlmostEqual(out['mix_pct'],500/9)
        self.assertAlmostEqual(out['paired_mcse_pp'],200/9)

    def test_fixed_controls_and_stopped_estimator_agree(self):
        panel = 'XMC2016'
        values = boot.load_scores(panel)['no_first']
        seed = study.TESTS['fresh'][0]
        rng = random.Random(seed)
        for main,held,fixed,extra in study.draws(panel,values,seed,3):
            boards,perm,cols = study.design.draw(rng,len(values))
            path = [values[i][j] for i,j in zip(boards,cols*4)]
            order = [x+1 for x in perm]
            self.assertFalse(extra)
            for n,(mu,se) in fixed.items():
                vs = [relative.ticks(x)/relative.SCALE for x in path[:n]]
                self.assertAlmostEqual(mu,sum(vs)/n)
                self.assertAlmostEqual(se,stdev(vs)/math.sqrt(n))
            for t,(n,mu,delta,reduced) in main.items():
                rows = {r['method']:r for r in cli.individual(path[:n],order,panel,t)}
                self.assertEqual(rows['raw_z']['boards'],n)
                self.assertEqual(rows['raw_z']['se_pp'],fixed[n][1])
                self.assertAlmostEqual(rows['residual_z']['estimate_pct'],mu-delta)
                self.assertAlmostEqual(rows['reduced_stop']['estimate_pct'],mu-reduced)
                self.assertAlmostEqual(rows['transfer']['estimate_pct'],mu-held['XMC'][t][2])

    def test_prefix_only(self):
        order = list(range(1,10))
        rows = list(cli.individual([4]*24+[None]*24,order,'STM32'))
        self.assertEqual(len(rows),len(ci.CENTERS))
        for r in rows:
            self.assertEqual((r['unused'],r['boards']),(24,24))
            self.assertAlmostEqual(r['upper_pct']-r['lower_pct'],r['width_pp'])
        with self.assertRaises(ValueError):
            list(cli.individual([0,100]*12,order,'XMC2016'))
        with self.assertRaises(ValueError):
            list(cli.individual([4]*24,[1]*9,'STM32'))


class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {k:cli.read(k) for k in ('coverage','stops','fixed','selection','cost')}

    def test_freeze_and_separate_draws(self):
        study.verify()
        for path,sha in report.LOCK.items():
            taltech.check_hash(ROOT/path,sha)
        seeds = {s for s,_ in (*study.TESTS.values(),study.REPLAY,study.CALIBRATE)}
        self.assertEqual(len(seeds),4)
        self.assertEqual(len(cli.read('replay')),120)
        for panel in cli.PANELS:
            tab = study.table(panel)
            for point in ('residual','reduced'):
                for t in study.TARGETS:
                    self.assertEqual(sum(tab[point,t,n]['trials'] for n in boot.CHECKS),study.CALIBRATE[1])

    def test_family_exclusion(self):
        sources = cli.read('sources')
        self.assertEqual(len(sources),56)
        for r in study.combine(sources):
            p,t = r['panel'],r['target']
            group = study.policy.PANELS[p]
            self.assertNotIn(group,ci.TRAIN[group].split('+'))
            selected = [v for v in sources if v['point']==group and v['target']==t]
            self.assertEqual({v['panel'] for v in selected},
                             {i for i,g in study.policy.PANELS.items() if group!=g})
            self.assertEqual(max(v['q'] for v in selected),study.table(p)['transfer',t,0]['q'])
        with self.assertRaises(ValueError):
            study.combine(sources+[dict(sources[0],point=study.policy.PANELS[sources[0]['panel']])])

    def test_counts_and_paired_comparators(self):
        for name,rows in self.rows.items():
            if name=='selection':
                continue
            def key(r):
                return r['sample'],r['panel'],r.get('target'),r.get('stop',r.get('boards'))
            lookup = {(key(r),r['method']):r for r in rows}
            self.assertEqual(len(lookup),len(rows))
            for r in rows:
                n = r['trials']
                self.assertAlmostEqual(r['coverage_pct'],100*r['hits']/n)
                self.assertAlmostEqual(r['estimate_low_pct']+r['estimate_high_pct']+r['coverage_pct'],100)
                self.assertEqual(r['sparse'],int(n<ci.MIN_CELL))
                self.assertEqual(r['near'],int(94.5<=r['low_pct']<=r['high_pct']<=95.5))
                ref = lookup.get((key(r),report.COMPARATOR[r['method']]))
                if ref is not None:
                    self.assertEqual(r['hits']-ref['hits'],r['gained']-r['lost'])
                    self.assertAlmostEqual(r['width_pp']-ref['width_pp'],r['width_delta_pp'])
                else:
                    self.assertEqual((name,r['plan'],r['method']),('cost','skip','residual_z'))

    def test_disjoint_strata_and_samples(self):
        def group(r):
            return r['panel'],r['target'],r['method']
        stops = self.rows['stops']
        whole = self.rows['coverage']
        self.assertEqual(len(whole),3*7*4*len(ci.CENTERS))
        parts = {(r['sample'],group(r),r['stop']):r for r in stops}
        for r in whole:
            s,k = r['sample'],group(r)
            early = parts.get((s,k,'early'),{})
            last = parts.get((s,k,48),{})
            for field in ('trials','hits','fallback','gained','lost'):
                self.assertEqual(early.get(field,0),sum(parts.get((s,k,n),{}).get(field,0) for n in (24,36)))
                self.assertEqual(r[field],early.get(field,0)+last.get(field,0))
            if s=='pooled':
                split = [x for x in whole if x['sample']!='pooled' and group(x)==k]
                self.assertEqual([x['trials'] for x in split],[50000,50000])
                self.assertEqual(r['hits'],sum(x['hits'] for x in split))
                self.assertAlmostEqual(r['width_pp'],sum(x['width_pp'] for x in split)/2)

    def test_matched_controls_and_cost_plans(self):
        for r in self.rows['selection']:
            fixed = [v for v in self.rows['fixed'] if v['panel']==r['panel']
                     and v['sample']==r['sample'] and v['method']=='raw_z']
            self.assertEqual(len(fixed),3)
            self.assertAlmostEqual(r['mix_pct'],sum(v['coverage_pct']*r['n'+str(v['boards'])]/r['trials']
                                                    for v in fixed))
        for r in self.rows['cost']:
            self.assertEqual(study.plans()[r['panel'],r['target']],r['plan'])
            if r['plan']=='skip':
                ref, = (x for x in self.rows['coverage'] if all(x[k]==r[k]
                        for k in ('sample','panel','method','target')))
                self.assertEqual(r['hits'],ref['hits'])
            else:
                self.assertEqual(r['panel'],'STM32')
                self.assertIn(r['method'],ci.PLAN_METHODS)

    def test_early_and_overall_conclusions_are_separate(self):
        pooled = [r for r in self.rows['coverage'] if r['sample']=='pooled']
        summary = {r['method']:r for r in cli.overview(pooled)}
        self.assertEqual([summary[m]['near'] for m in ('residual_z','pooled','by_stop','transfer')],[8,28,28,0])
        early = [r for r in self.rows['stops'] if r['sample']=='pooled' and r['stop']=='early'
                 and r['method']=='by_stop']
        self.assertEqual(sum(r['near'] for r in early),27)
        rare, = (r for r in early if not r['near'])
        self.assertEqual((rare['panel'],rare['target'],rare['hits'],rare['fallback']),('STM32',.2,52,71))


class Command(unittest.TestCase):
    def cli(self,*args,ok=True):
        proc = subprocess.run([sys.executable,'-BS','src/intervals.py',*args],cwd=ROOT,
                              text=True,capture_output=True)
        self.assertEqual(proc.returncode,0 if ok else 2,proc.stderr)
        return proc.stdout

    def test_scores_and_incompatible_options(self):
        args = ('--scores','examples/residual_scores.json','--chip','XMC2016')
        self.cli(*args,ok=False)
        order = tuple(map(str,range(1,10)))
        row, = json.loads(self.cli(*args,'--order',*order,'--format','json','--method','by_stop'))
        self.assertEqual((row['boards'],row['basis']),(24,'24'))
        self.assertAlmostEqual(row['width_pp'],2*study.table('XMC2016')['residual',.4,24]['q'])
        self.cli('--view','fixed','--target-rmse','.4',ok=False)
        self.cli('--view','coverage','--method','plan_cal',ok=False)

    def test_saved_views(self):
        self.assertIn('과소',self.cli('--view','overview'))
        args = ('--format','json','--chip','XMC2016','--method','by_stop')
        r, = json.loads(self.cli('--view','early',*args))
        self.assertEqual((r['hits'],r['trials']),(67645,71244))
        self.assertEqual({r['stop'] for r in json.loads(self.cli('--view','stops',*args))},{24,36,48})
        self.assertIn('independent_30x3',self.cli('--view','cost','--format','csv','--chip','STM32'))


if __name__=='__main__':
    unittest.main()
