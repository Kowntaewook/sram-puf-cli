"""Precision design, accounting, coverage, sensitivity and CLI checks."""
import csv
from itertools import combinations
import json
from pathlib import Path
from statistics import fmean, variance
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import interval_method as ci
import portable48 as display
import precision48_design as design
import precision48_method as rule

try:
    import numpy as np
    import precision48_study as study
    import precision48_uno as uno
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


def read(name,**filters):
    with (rule.OUT/(name+'.csv')).open() as f:
        return [{k:display.parse(v) for k,v in row.items()} for row in csv.DictReader(f)
                if all(str(value)==row[key] for key,value in filters.items())]


def thermal_rows(plan):
    return [[(i*j+item['slot'])/10 for i,j in combinations(
            (1,2,item['position_a'],item['position_b']),2)] for item in plan]


class Precision(unittest.TestCase):
    def cli(self,*args,data=None,code=0):
        run = subprocess.run([sys.executable,'-BS',str(ROOT/'src/precision48.py'),*args,
                              '--format','json'],input=json.dumps(data),text=True,capture_output=True)
        self.assertEqual(run.returncode,code,run.stderr)
        self.assertNotIn('Traceback',run.stderr)
        if not code:
            return json.loads(run.stdout)

    def test_width_components(self):
        rows = read('variance')
        self.assertEqual([round(r['within_pct'],1) for r in rows if r['method']=='lean'],
                         [82.5,88.2,88.7])
        for r in rows:
            self.assertAlmostEqual(r['between']+r['within'],r['raw_rmse_pp']**2)
        for n in (24,30,36):
            old,new,full = [r for r in rows if r['n']==n]
            self.assertEqual(old['between'],full['between'])
            self.assertAlmostEqual(old['within']*old['bits'],new['within']*new['bits'])

    def test_historical_exposure(self):
        old,*parts = read('exposure',method='sample3')
        self.assertEqual((old['hits'],old['trials']),(544987,600000))
        for k in ('hits','trials'):
            self.assertEqual(sum(r[k] for r in parts),old[k])
        diag, = read('diagnosis')
        self.assertAlmostEqual(diag['miss_probability_pct'],100*(7/9)**3)
        self.assertEqual((diag['rank'],diag['temperature_c'],diag['affected_pairs']),(2,-11,8))
        self.assertLess(parts[0]['coverage_pct'],85)
        self.assertLess(parts[0]['bias_pp'],-.8)

    def test_criterion_and_pooling(self):
        for view in ('xmc','follow_xmc','uno','follow_uno','repeat'):
            groups = {}
            for r in read(view):
                key = tuple(r.get(k) for k in ('panel','method','target','stop'))
                groups.setdefault(key,[]).append(r)
                self.assertEqual(r['near'],ci.coverage(r['hits'],r['trials'])['near'])
                self.assertLessEqual(r['hits']+r['invalid'],r['trials'])
            for rows in groups.values():
                pooled, = [r for r in rows if r['sample']=='pooled']
                seeds = [r for r in rows if r['sample']!='pooled']
                self.assertEqual(len(seeds),16 if view=='repeat' else 2)
                for k in ('hits','trials','invalid','gained','lost'):
                    self.assertEqual(pooled[k],sum(r[k] for r in seeds))
                for k in ('width_pp','bias_pp'):
                    self.assertAlmostEqual(pooled[k],sum(r[k]*r['trials'] for r in seeds)/pooled['trials'])

    def test_resource_equality(self):
        for prefix in ('','follow_'):
            cost = read(prefix+'cost')
            def key(r):
                return (r['sample'],r['stop'],r['target'])
            lean = {key(r):r for r in cost if r['method']=='lean'}
            for row in cost:
                self.assertLessEqual(row['peak'],48)
                if row['method']!='fixed46':
                    self.assertEqual(row,dict(lean[key(row)],method=row['method']))
            for stop in ('all','early'):
                group = read(prefix+'xmc',sample='pooled',panel='XMC2016',stop=stop)
                ref = {r['target']:r for r in group if r['method']=='lean'}
                for method in (('stable512','staged') if prefix else ('stable512',)):
                    selected = [r for r in group if r['method']==method]
                    self.assertEqual(sum(r['near'] for r in selected),4)
                    for r in selected:
                        self.assertLess(r['width_pp'],ref[r['target']]['width_pp'])
                        self.assertLess(r['rmse_pp'],ref[r['target']]['rmse_pp'])

    def test_staged_uses_the_observed_stop(self):
        rows = read('follow_xmc')
        bank = {(r['panel'],r['sample'],r['target'],r['stop'],r['method']):r for r in rows}
        for (p,s,t,k,name),r in bank.items():
            if name=='staged' and k in (24,36,48):
                other = bank[p,s,t,k,'stable'+str(design.draws('staged',k))]
                self.assertEqual(r,dict(other,method=name))
        for m,count in [('lean',5),('stable512',6),('staged',10)]:
            group = read('follow_xmc',sample='pooled',panel='XMC2016',method=m)
            self.assertEqual(sum(r['near'] for r in group if r['stop'] in (24,36,48)),count)
        rows = read('follow_xmc',sample='pooled',panel='XMC2015',method='staged',stop='early')
        self.assertEqual(sum(r['near'] for r in rows),1)

    def test_separate_repeat_and_remaining_failure(self):
        for method,count in [('lean',5),('staged',11)]:
            rows = read('repeat',sample='pooled',method=method)
            for target in rule.PREFIX:
                group = [r for r in rows if r['target']==target]
                self.assertEqual(sum(r['trials'] for r in group if r['stop'] in (24,36,48)),8000000)
                self.assertEqual(sum(r['near'] for r in group if r['stop'] in ('all','early')),2)
            self.assertEqual(sum(r['near'] for r in rows if r['stop'] in (24,36,48)),count)
        miss, = [r for r in rows if not r['near']]
        self.assertEqual((miss['target'],miss['stop']),(.5,48))
        self.assertLess(miss['low_pct'],94.5)

    def test_thermal_costs_and_sensitivity(self):
        levels = read('levels')
        natural = ('Temperature','Grid1','Grid2','Grid3')
        self.assertEqual(len({r['temperature_c'] for r in levels if r['panel'] in natural}),36)
        for panel in natural:
            rows = {r['method']:r for r in read('follow_uno',sample='pooled',panel=panel)}
            for name in ('cold2','distinct'):
                r = rows[name]
                self.assertEqual((r['near'],r['peak'],r['max_records']),(1,10,50))
                self.assertLess(r['records'],rows['sample3']['records'])
                self.assertLess(r['width_pp'],rows['sample3']['width_pp'])
        swap, = read('follow_uno',sample='pooled',panel='Swap2and7',method='distinct')
        self.assertLess(swap['coverage_pct'],70)
        self.assertEqual(swap['near'],0)

    def test_live_prefix(self):
        args = ('--total','143','--method','staged','--target-rmse','.2')
        self.cli(*args,'--scores','-',data=[],code=2)
        plan = self.cli(*args,'--stop','48','--schedule','--seed','9','--addresses','64')
        self.assertEqual(len(plan),36*40)
        self.assertTrue(all(1<=r['position_a']<r['position_b']<=9 and 0<=r['bit_index']<64
                            for r in plan))
        rows = [dict(mean_pct=3+i/100,mismatches=i%5) for i in range(36)]
        for k,m in ((24,512),(36,40),(48,40)):
            r, = self.cli(*args,'--stop',str(k),'--scores','-',data=rows)
            self.assertEqual((r['boards'],r['bits']),(36,m))
            self.assertGreater(r['upper_pct'],r['lower_pct'])
        for bad in (True,41,-1,1.5):
            with self.assertRaises(ValueError):
                design.interval([dict(rows[0],mismatches=bad)]+rows[1:],143,.2,40)
        with self.assertRaises(ValueError):
            design.interval([dict(rows[0],mean_pct=56)]+rows[1:],143,.2,40)
        self.cli('--view','cost','--method','unknown',code=2)

    def test_distinct_schedule_and_score(self):
        for seed in range(40):
            plan = list(design.distinct_schedule(seed))
            self.assertEqual(len(plan),15)
            self.assertEqual(len({(x['slot'],x['position_a'],x['position_b']) for x in plan}),15)
            self.assertTrue(all(3<=x['position_a']<x['position_b']<=9 for x in plan))
        for method in design.THERMAL:
            args = ('--method',method,'--seed','42')
            plan = self.cli(*args,'--schedule')
            self.assertEqual(len({x['slot'] for x in plan}),10)
            rows = thermal_rows(plan)
            out, = self.cli(*args,'--scores','-',data=rows)
            scores = [[] for i in range(10)]
            for item,row in zip(plan,rows):
                scores[item['slot']-1].append(rule.weighted(*row))
            self.assertAlmostEqual(out['verification_pct'],fmean(map(fmean,scores)))
            factor = (10*20/21-2.5) if method=='distinct' else 7.5
            s2 = fmean(variance(row) for row in scores if len(row)>1)
            self.assertAlmostEqual(out['width_pp'],2*rule.T5*(s2*factor/100)**.5)
            rows[next(i for i,x in enumerate(plan) if x['replicate']==2)][0] += .1
            self.cli(*args,'--scores','-',data=rows,code=2)
            self.cli(*args,'--scores','-',data=[[0]*6]*15,code=2)

    def test_exact_warm_pair_enumeration(self):
        v = {(i,j):i*j/10 for i,j in rule.PAIRS}
        means = [rule.weighted(*(v[p] for p in combinations((1,2,i,j),2))) for i,j in rule.WARM]
        self.assertAlmostEqual(fmean(means),fmean(v.values()))
        # Finite population variance of the mean of two distinct draws.
        z = [fmean(pair) for pair in combinations(means,2)]
        self.assertAlmostEqual(fmean((x-fmean(z))**2 for x in z),19/42*variance(means))

    @unittest.skipIf(np is None,'NumPy needed only for replay parity')
    def test_locked_vector_and_scalar(self):
        study.verify()
        for t,n in rule.PREFIX.items():
            for m in (40,512):
                rows = [dict(mean_pct=2+i/10,mismatches=i%4) for i in range(n)]
                scalar = design.interval(rows,143,t,m)
                y = np.array([[r['mean_pct'] for r in rows]])
                draws = np.array([[r['mismatches']*100/m for r in rows]])
                vector = study.stabilized(y,draws,143,m)[:,0]
                np.testing.assert_allclose(vector,[scalar[k] for k in
                    ('verification_pct','lower_pct','upper_pct')],rtol=0,atol=1e-12)
        v = np.arange(360).reshape(10,36)/10
        np.testing.assert_allclose(uno.table(v).mean(1),v.mean(1))
