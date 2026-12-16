"""Contracts for the stopped round contrast, the 62 prior losses and new scales."""
from collections import Counter
from decimal import Decimal
import json
import math
from pathlib import Path
import random
import statistics
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import balanced_adjustment as balanced
import boot
import guard_study
import round_adjustment as rule
import round_study as study
import rounds
import tail_adjustment as tail


class RoundRule(unittest.TestCase):
    def test_membership_and_ties(self):
        self.assertEqual(len(rule.SLOTS),9)
        self.assertTrue(all(len(s)==4 for s in rule.SLOTS))
        self.assertEqual(rule.concentration([5]*24),(.5,None))
        rng = random.Random(7125)
        for n in boot.CHECKS:
            for _ in range(20):
                values = [rng.randrange(8) for _ in range(n)]
                contrasts = []
                for j in range(9):
                    a,b = [],[]
                    for i,v in enumerate(values):
                        (a if j in boot.BLOCK[i%12] else b).append(v)
                    contrasts.append(sum((x>y)+.5*(x==y) for x in a for y in b)/(len(a)*len(b)))
                best = max(contrasts)
                winner = contrasts.index(best) if contrasts.count(best)==1 else None
                self.assertEqual(rule.concentration(values),(best,winner))

    def test_prefix_translation_and_trim(self):
        data = [Decimal('4.3') if 0 in t else Decimal('3.75') for t in boot.BLOCK]*2
        data[2] = Decimal('1.8')
        def measured():
            yield from data
            self.fail('The estimator read a future score')
        x,a = rule.observe(measured(),.4,9)
        y,b = rule.observe([v+2 for v in data]+[20]*24,.4,9)
        self.assertEqual((x.boards,a.reason,a.strength,a.weight),(24,'round',1.,1.))
        self.assertEqual(a,b)
        self.assertAlmostEqual(y.mean-x.mean,2)
        truncated = float(statistics.mean(sorted(data)[4:-4]))
        self.assertAlmostEqual(x.mean-a.shift,truncated+rule.excess())
        self.assertAlmostEqual(rule.excess(),.31039049985437606)
        self.assertEqual(rule.individual([4]*24,9,.4)['reason'],'hold')

    def test_original_101_policy_and_inputs(self):
        rng = random.Random(11)
        for _ in range(80):
            values = [rng.choice([3,3.5,3.9,4.1,4.2,10]) for _ in range(48)]
            for ref in (9,101):
                result = rule.individual(values,ref,.4)
                updated = balanced.individual(values,ref,.4)
                early = values[:result['boards']]
                self.assertTrue(min(early)<=updated['estimate_pct']<=max(early))
                if ref==101 or result['tail_weight']:
                    self.assertEqual(updated['estimate_pct'],result['estimate_pct'])
                self.assertTrue(min(early)<=result['estimate_pct']<=max(early))
                if ref==101:
                    self.assertEqual(result['estimate_pct'],tail.individual(values,101,.4)['estimate_pct'])
        for values in ([1]*25,[True]*24,[math.inf]*24,[2,12]*12):
            with self.assertRaises(ValueError):
                rule.individual(values,9,.4)
        with self.assertRaises(ValueError):
            rule.individual([5]*24,8,.4)

    def test_refinement_formula_and_location(self):
        # A broad range, narrow center, no shared-position winner, mild asymmetry.
        data = [1,3,3.2,3.3,3.4,3.6,3.8,3.9,4,4.2,4.4,6]*2
        x,a = balanced.observe(data,.4,9)
        self.assertEqual((x.boards,a.reason),(24,'blend'))
        center = (min(data)+max(data))/2
        expected = .9*statistics.mean(data)+.05*(statistics.median(data)+center)
        self.assertAlmostEqual(x.mean-a.shift,expected)
        y,b = balanced.observe([Decimal(str(z))+2 for z in data],.4,9)
        self.assertEqual(a,b)
        self.assertAlmostEqual(y.mean-x.mean,2)
        def measured():
            yield from data
            self.fail('Read past stop')
        self.assertEqual(balanced.observe(measured(),.4,9),(x,a))

    def test_cli(self):
        def cli(*args,stdin=None,code=0):
            p = subprocess.run([sys.executable,'-B','-S',str(ROOT/'src/rounds.py'),*args],
                               text=True,input=stdin,capture_output=True)
            self.assertEqual(p.returncode,code,p.stderr)
            self.assertNotIn('Traceback',p.stderr)
            return p.stdout
        scores = (ROOT/'examples/taltech_p6_scores.json').read_text()
        row, = json.loads(cli('--scores','-','--reference','9','--format','json',stdin=scores))
        self.assertEqual((row['applied'],row['boards']),(False,24))
        self.assertEqual(len(cli('--view','prior62','--repeat','--format','csv').splitlines()),63)
        self.assertIn('중점',cli('--view','causes'))
        self.assertIn('prior62',cli())
        cli('--reference','9',code=2)
        cli('--view','extra','--repeat',code=2)
        cli('--target-rmse','.4',code=2)


class RoundReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lock = study.verify()
        cls.data = {s:rounds.read(s) for s in ('main','repeat','extra','fresh')}

    def test_prior_set_and_loss_partition(self):
        old,lost = study.baseline()
        causes = rounds.read('causes')
        self.assertEqual({study.key(r) for r in causes},lost)
        self.assertEqual(len(causes),62)
        self.assertEqual(Counter(r['dominant'] for r in causes),{'tail_only':43,'mid_only':18,'both':1})
        for r in causes:
            ref = old[study.key(r)]
            self.assertAlmostEqual(r['loss_mse_pp2'],
                float(ref['robust_rmse_pp'])**2-float(ref['midpoint_rmse_pp'])**2,places=12)
            self.assertAlmostEqual(sum(r[p+'_mse_pp2'] for p in study.PARTS),r['loss_mse_pp2'])
            self.assertEqual(sum(r[p+'_n'] for p in study.PARTS),r['trials'])
        for name in ('main','repeat'):
            data = self.data[name]
            self.assertEqual(len(data),372)
            self.assertEqual({study.key(r) for r in data},set(old))
            self.assertEqual({study.key(r) for r in data if r['prior_loss']},lost)
            for r in data:
                study.validate(r,old)
                if name=='repeat':
                    self.assertEqual((r['seed'],r['trials']),(20261219,50000 if r['prior_loss'] else 10000))
            new = rounds.saved('new-loss',repeat=name=='repeat')
            self.assertEqual({study.key(r) for r in new},{study.key(r) for r in data
                if r['family']!='original' and study.key(r) not in lost and
                r['balanced_rmse_pp']>r['midpoint_rmse_pp']+1e-12})

    def test_extra_moments(self):
        for name,panel,y,ref in guard_study.panels(self.lock):
            if ref==101:
                continue
            sd = statistics.pstdev(v for row in panel for v in row)
            cases = list(study.extra_cases(panel))
            self.assertEqual(len(cases),8)
            fresh = list(study.extra_cases(panel,True))
            self.assertEqual(len(fresh),6)
            for data,record in cases+fresh:
                if data is None:
                    self.assertEqual(record['status'],'outside_score_range')
                    continue
                flat = [v for row in data for v in row]
                self.assertLessEqual(max(flat),200/3)
                self.assertGreaterEqual(min(flat),0)
                self.assertAlmostEqual(statistics.fmean(flat),y,places=12)
                self.assertAlmostEqual(statistics.pstdev(flat),sd*record['sd_factor'],places=12)

    def test_ledger(self):
        rows = sum(self.data.values(),[])
        self.assertEqual(len(rows),1136)
        self.assertEqual(sum(r['trials'] for r in rows),18520000)
        self.assertEqual(list(study.summaries(rows,'balanced')),rounds.read('summary'))
        for r in rows:
            self.assertEqual(r['n24']+r['n36']+r['n48'],r['trials'])
            self.assertEqual(sum(r['n_'+k] for k in balanced.LABELS),r['trials'])
            self.assertLessEqual(r['helped']+r['harmed'],r['applied'])
            self.assertEqual(r['stop_diff'],0)
            if r['family']=='original':
                self.assertEqual(r['changed_plus2'],0)
                self.assertLess(r['max_translation_error_pp'],1e-12)
            if r['reference']==101:
                self.assertEqual(r['robust_rmse_pp'],r['balanced_rmse_pp'])
            for method in study.METHODS:
                self.assertAlmostEqual(r[method+'_minus_balanced_mse_pp2'],
                    r[method+'_rmse_pp']**2-r['balanced_rmse_pp']**2,places=11)
                self.assertGreaterEqual(r[method+'_mcse_pp2'],0)

    def test_truth_only_used_for_scoring(self):
        name,panel,y,ref = list(guard_study.panels(self.lock))[1]
        meta = dict(panel=name,reference=ref,family='original',scenario='original',target_rmse_pp=.4,
                    prior_loss=0,sample='main',seed=boot.SEED,trials=500)
        a,b = (study.evaluate(meta,panel,z)[2] for z in (y,y+1))
        self.assertNotEqual(a['balanced_rmse_pp'],b['balanced_rmse_pp'])
        for k in ['n24','n36','n48','applied',*('n_'+s for s in rule.LABELS)]:
            self.assertEqual(a[k],b[k])


if __name__=='__main__':
    unittest.main()
