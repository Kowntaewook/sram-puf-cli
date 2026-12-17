"""Unit checks and consistency across natural, conditional and independent samples."""
import json
import math
from pathlib import Path
import shutil
from statistics import fmean, stdev
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

import interval_extension as cli
import interval_extension_method as method
import interval_method as ci
import interval_study as prior
import intervals
import rare_study as rare
import relative

try:
    import numpy as np
    import interval_extension_study as study
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


class Audit(unittest.TestCase):
    def test_independent_inputs(self):
        for n in method.SIZES:
            for x in ([15.3]*n,[4]*(n-1)+[False],[4]*(n-1)+[float('nan')],[3]*(n-1)+[101]):
                with self.assertRaises(ValueError):
                    method.independent(x)
        for x in ([1,2],None,[5,6]*24):
            with self.assertRaises(ValueError):
                method.independent(x)

    def test_moments_and_reflection(self):
        scores = [1,2,3,4,5,15]*12
        for name in ('t','cf','adjusted'):
            out = method.independent(scores,name)
            mirror = method.independent([20-v for v in scores],name)
            self.assertAlmostEqual(out['estimate_pct'],5)
            self.assertAlmostEqual(out['lower_pct'],20-mirror['upper_pct'])
            self.assertGreater(out['width_pp'],0)
            if name=='t':
                self.assertAlmostEqual(out['width_pp'],2*method.T[72]*stdev(scores)/math.sqrt(72))
            else:
                self.assertGreater(out['upper_pct']+out['lower_pct'],10)

    def test_draws_can_repeat(self):
        a = list(method.schedule(1,72,42))
        self.assertEqual(a,list(method.schedule(1,72,42)))
        self.assertTrue(all(v['board']==1 and 1<=v['position_a']<v['position_b']<=9 for v in a))
        self.assertLess(len({(v['position_a'],v['position_b']) for v in a}),72)

    @unittest.skipUnless(np is not None,'NumPy is only needed for simulation.')
    def test_independent_batch_matches_cli(self):
        study.verify()
        for panel,values,truth in prior.panels():
            grid = study.pair_values(panel)
            self.assertEqual(len(grid),len(values))
            self.assertAlmostEqual(fmean(map(fmean,grid)),truth)
            j = list(prior.policy.PANELS).index(panel)
            rng = np.random.Generator(np.random.PCG64([31,9173,j]))
            scores = np.array(grid).ravel()[rng.integers(len(grid)*36,size=method.PRIMARY)].tolist()
            observed = study.audit_rows(panel,31,2)
            for n in method.SIZES:
                for name in ('t','cf','adjusted'):
                    r = method.independent(scores[:n],name)
                    for k,key in enumerate(('estimate_pct','lower_pct','upper_pct')):
                        self.assertAlmostEqual(observed[f'{name}_{n}'][k,0],r[key])

    @unittest.skipUnless(np is not None,'NumPy is only needed for simulation.')
    def test_cost_bounds(self):
        for p in intervals.PANELS:
            total = len(study.pair_values(p))
            for n in method.SIZES:
                r = study.resources(p,total,n)
                self.assertLessEqual(r['unique_boards'],min(total,n))
                self.assertLessEqual(r['unique_positions'],min(9*total,2*n))
                self.assertGreaterEqual(r['readouts'],r['unique_positions'])
                self.assertLessEqual(r['readouts'],total*(101 if p=='XMC2016' else 10))


class Local(unittest.TestCase):
    def test_directions_and_untouched_cells(self):
        extra = method.rare_table()
        self.assertEqual(set(extra),set(rare.STRATA))
        for p in intervals.PANELS:
            table = prior.table(p)
            for n in (24,36,48):
                for t in prior.TARGETS:
                    r = method.local_errors(p,t,n,table,extra)
                    q,_ = ci.local(table,'residual',t,n)
                    self.assertEqual(r['by_stop'],(-q,q))
                    if p!='STM32' or (t,n) not in extra:
                        self.assertEqual(r['by_stop'],r['directional'])
                    else:
                        self.assertLess(table['residual',t,n]['trials'],1000)
                        self.assertGreaterEqual(int(extra[t,n]['trials']),1000)
        a,b = method.local_errors('STM32',.2,36,prior.table('STM32'),extra)['directional']
        self.assertLess(5-b,4.5)
        self.assertLess(5-a,5.2)

    def test_prefix_and_point_unchanged(self):
        order = list(range(1,10))
        scores = [4,4.25]*12+[None]*24
        base = next(r for r in intervals.individual(scores,order,'STM32',.2) if r['method']=='by_stop')
        old,absolute,new = cli.stopped('STM32',scores,order,.2)
        self.assertEqual((new['boards'],new['unused'],new['replaced']),(24,24,True))
        self.assertEqual(old['lower_pct'],base['lower_pct'])
        self.assertEqual(new['estimate_pct'],base['estimate_pct'])
        self.assertLess(new['width_pp'],absolute['width_pp'])

    def test_rare_order_statistics(self):
        self.assertEqual(rare.limits(range(79)),dict(left_error=1,right_error=77))
        with self.assertRaises(ValueError):
            rare.limits(range(38))
        data,ticks,truth = rare.grid()
        self.assertEqual(len(data.splitlines()),96)
        self.assertAlmostEqual(truth,prior.old.correction.nine_mean(prior.old.correction.calendar_panel()))
        self.assertTrue(all(abs(ticks[u]/relative.SCALE-u*5/98304)<1e-12 for u in ticks))

    @unittest.skipUnless(shutil.which('c++'),'C++17 is only needed for rejection sampling.')
    def test_filter_and_boundary(self):
        # Exactly constant board scores stop at 24. Widely separated levels force 48.
        with TemporaryDirectory() as tmp:
            exe = rare.compile_filter(tmp)
            lines = rare.grid()[0].splitlines()[:12]
            for scale,want in ((0,(2,24)),(250000,(4,48))):
                data = lines+[' '.join([str(i*scale)]*84) for i in (0,1) for _ in range(42)]
                proc = subprocess.run([exe,'22','200','50'],input='\n'.join(data)+'\n',
                                      capture_output=True,text=True,check=True)
                found = []
                for row in proc.stdout.splitlines():
                    d,n,slot,*vals = map(int,row.split())
                    path = [relative.ticks(v*5/98304) for v in vals]
                    self.assertEqual(relative.observe_ticks(path,d/10).boards,n)
                    found.append((d,n))
                self.assertIn(want,found)
                if not scale:
                    self.assertEqual(len(found),200)


class Evidence(unittest.TestCase):
    def test_reproduction(self):
        rows = cli.read('coverage')+cli.read('stops')
        if np is not None:
            study.replay(rows)
        prev = [r for r in rows if r['sample']=='old_pooled' and r['panel']=='STM32'
                and r['target']==.2 and r['method']=='by_stop' and r['stop']=='early']
        self.assertEqual([(r['hits'],r['trials']) for r in prev],[(52,71)])
        trans = [r for r in rows if r['method']=='transfer' and r['sample']=='old_pooled'
                 and r['stop']=='all']
        self.assertEqual((len(trans),sum(r['near'] for r in trans)),(28,0))

    def test_matched_counts_and_wilson(self):
        for name in ('coverage','stops','rare'):
            rows = cli.read(name)
            key = lambda r:(r['sample'],r['panel'],r['target'],r['stop'])
            ref = {(key(r),r['method']):r for r in rows}
            self.assertEqual(len(ref),len(rows))
            for r in rows:
                other = ref[key(r),r['against']]
                self.assertEqual(r['trials'],other['trials'])
                self.assertEqual(r['hits']-other['hits'],r['gained']-r['lost'])
                self.assertAlmostEqual(r['coverage_pct'],100*r['hits']/r['trials'])
                self.assertEqual(ci.coverage(r['hits'],r['trials'])['near'],r['near'])
                self.assertAlmostEqual(r['estimate_low_pct']+r['estimate_high_pct']+r['coverage_pct'],100)
                if r['method']=='directional':
                    self.assertEqual(other['rmse_pp'],r['rmse_pp'])
                    if r['panel']!='STM32' or r['target']==.3:
                        self.assertEqual((r['gained'],r['lost']),(0,0))

    def test_rare_strata(self):
        rows = cli.read('rare')
        for name in ('by_stop','absolute','directional'):
            part = [r for r in rows if r['method']==name and r['target']==.2]
            for sample in ('fresh','confirm','pooled'):
                v = {r['stop']:r for r in part if r['sample']==sample}
                for k in ('trials','hits','gained','lost'):
                    self.assertEqual(v[24][k]+v[36][k],v['early'][k])
                if name=='directional':
                    self.assertTrue(v['early']['near'])
            for k in ('trials','hits'):
                self.assertEqual(v['early'][k],sum(r[k] for r in part if r['stop']=='early' and
                                                    r['sample']!='pooled'))

    def test_audit_not_counted_as_independent_targets(self):
        pooled = [r for r in cli.read('coverage') if r['sample']=='pooled' and r['method']=='adjusted_288']
        for panel in intervals.PANELS:
            part = [r for r in pooled if r['panel']==panel]
            self.assertEqual(len(part),4)
            self.assertEqual(len({r['hits'] for r in part}),1)
            self.assertTrue(all(r['trials']==200000 for r in part))

    def test_confirmation_and_precision(self):
        rows = cli.read('audit')
        for sample in ('fresh','confirm','pooled'):
            data = [r for r in rows if r['sample']==sample and r['method']=='cf_288']
            full = [r for r in data if r['stop']=='all']
            self.assertEqual(len(full),7)
            self.assertEqual(sum(r['near'] for r in full),7)
            for r in full:
                for t in prior.TARGETS:
                    cells = [v for v in data if v['panel']==r['panel'] and v['target']==t
                             and v['stop'] in (24,36,48)]
                    for field in ('hits','trials'):
                        self.assertEqual(sum(v[field] for v in cells),r[field])
        extra, = [r for r in cli.read('precision') if r['method']=='directional']
        self.assertEqual(extra['candidates'],1280000000)
        self.assertTrue(extra['near'])
        rare, = [r for r in rows if r['sample']=='rare' and r['method']=='cf_288' and r['stop']=='early']
        self.assertEqual(rare['trials'],238523)

    def test_terminal(self):
        def run(*args,data=None,ok=True):
            cmd = [sys.executable,'-BS','src/interval_extension.py','--format','json',*args]
            p = subprocess.run(cmd,cwd=ROOT,capture_output=True,text=True,input=data)
            self.assertEqual(p.returncode,0 if ok else 2,p.stderr)
            if ok:
                return json.loads(p.stdout)
        self.assertEqual(len(run('--schedule','60','--size','72','--seed','19')),72)
        x, = run('--pairs','-',data=json.dumps([4,6]*36))
        self.assertEqual((x['estimate_pct'],x['method']),(5,'cf'))
        self.assertEqual(len(run('--view','audit','--method','cf_288')),7)
        run('--view','audit','--target-rmse','.2',ok=False)
        run('--pairs','-','--chip','STM32',data='[]',ok=False)
        run('--view','stops','--method','bad',ok=False)
        rows = run('--view','early-summary')
        self.assertTrue(any(r['method']=='directional' and r['conditions']==28 for r in rows))


if __name__=='__main__':
    unittest.main()
