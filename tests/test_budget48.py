"""Recompute costs, population variance, locked choices and conditional denominators."""
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
from statistics import fmean, pvariance, stdev
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

import budget48 as cli
import budget48_method as model
import interval_method as ci
import relative

try:
    import numpy as np
    import budget48_check as check
    import budget48_report as report
    import budget48_study as b
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


def run(*args,stdin=None,success=True):
    out = subprocess.run([sys.executable,'-BS',str(ROOT/'src/budget48.py'),'--format','json',*args],
                         text=True,input=stdin,capture_output=True)
    if out.returncode!=(0 if success else 2):
        raise AssertionError(out.stderr or out.stdout)
    return json.loads(out.stdout) if success else out.stderr


class Budget(unittest.TestCase):
    def test_pair_covariance_for_every_subset(self):
        pairs = {(i,j):(5*i+7*j+i*j)%11 for i,j in combinations(range(9),2)}
        for k in model.K:
            values = [model.board([pairs[p] for p in combinations(g,2)],k)
                      for g in combinations(range(9),k)]
            y,w = zip(*values)
            self.assertAlmostEqual(fmean(y),fmean(pairs.values()))
            self.assertAlmostEqual(fmean(w),pvariance(y))
        self.assertAlmostEqual(model.board([2,3,4],3)[1],8/9)

    def test_slots_repeat_and_stay_in_budget(self):
        tail = list(reversed(range(36,48)))
        self.assertEqual(model.map_slots([7,36,100,100,35,36],tail),[7,47,46,46,35,47])
        self.assertEqual(model.map_slots(list(range(60,72)),tail),tail)
        with self.assertRaises(ValueError):
            model.map_slots([3]*13,tail)

    def test_cli_independent_and_rejections(self):
        args = ['--method','reserve_8','--total','84']
        result = run(*args,'--schedule','--seed','101')
        self.assertEqual(len(result),8)
        self.assertTrue(all(1<=r['board_slot']<=48 and 1<=r['positions'][0]<r['positions'][1]<=9
                            for r in result))
        self.assertEqual(result,run(*args,'--schedule','--seed','101'))
        x = list(range(8))
        row, = run(*args,'--scores','-',stdin=json.dumps(x))
        self.assertAlmostEqual(row['width_pp'],2*model.T[8]*stdev(x)/math.sqrt(8))
        for bad in ([2]*8,x[:-1],x[:-1]+[False],x[:-1]+[math.nan]):
            run(*args,'--scores','-',stdin=json.dumps(bad),success=False)
        run('--method','shared','--schedule','--seed','4','--total','47',success=False)
        run('--method','calendar','--total','84','--scores','-',stdin=json.dumps([1]*30),success=False)

    def test_holdout_and_calendar_designs(self):
        for chip,n,k,N in [('XMC2016',24,6,143),('STM32',40,8,84),('RF_128x64_m4_a',40,8,50)]:
            rows = run('--schedule','--total',str(N),'--method','holdout','--chip',chip,'--seed','42')
            self.assertEqual([r['board_slot'] for r in rows],list(range(1,n+1)))
            self.assertTrue(all(len(set(r['positions']))==k for r in rows))
        scores = [[i,i+1,i+2] for i in range(30)]
        r, = run('--method','calendar','--scores','-','--total','84',stdin=json.dumps(scores))
        self.assertEqual((r['estimate_pct'],r['k'],r['boards']),(15.5,3,30))

    def test_cost_cap_and_control(self):
        rows = run('--view','cost')+run('--view','rare-cost')+run('--view','rare-check')
        for r in rows:
            self.assertAlmostEqual(r['cost']-r['before_cost'],r['added'])
            self.assertLessEqual(r['before_boards'],r['boards'])
            self.assertLessEqual(r['before_cycles'],r['cycles'])
            if r['method']!='cf_288':
                self.assertLessEqual(r['peak'],48)
            if r['method']=='calendar':
                self.assertEqual(r['added'],0)
        self.assertTrue(any(r['method']=='cf_288' and r['peak']>48 for r in rows))
        fixed, = [r for r in rows if r['method']=='calendar' and r['target']==.4]
        self.assertEqual((fixed['boards'],fixed['cycles'],fixed['cost']),(30,90,1049862))

    def test_separate_checks_and_strata(self):
        for name in ('coverage','sensitivity','transfer','rare','rare_check'):
            totals = defaultdict(dict)
            for r in cli.read(name):
                self.assertEqual(r['near'],ci.coverage(r['hits'],r['trials'])['near'])
                totals[r['sample'],r['panel'],r['target'],r['method']][r['stop']] = r
            for (s,p,t,m),part in totals.items():
                for k in ('trials','hits'):
                    for stop,ns in [('all',(24,36,48)),('early',(24,36))]:
                        if stop in part:
                            self.assertEqual(part[stop][k],sum(part[n][k] for n in ns if n in part))
                if name=='rare' and s=='pooled' and t==.2 and m=='reserve_8':
                    self.assertEqual((part['early']['trials'],part['early']['near']),(238523,1))
                if name=='rare_check':
                    self.assertEqual((s,part[48]['trials'],part[48]['near']),('additional',41211,1))
        counts = {r['method']:r['near'] for r in run()}
        self.assertEqual((counts['holdout'],counts['shared'],counts['sensitivity']),(24,28,28))
        self.assertEqual((counts['reserve_8'],counts['reserve_12']),(4,8))
        for original,transport in [('coverage','transfer'),('cost','transfer_cost')]:
            def key(r):
                return (r['method'],r['sample'],r['target'],str(r.get('stop')))
            actual = [r for r in cli.read(transport) if r['panel']=='STM32']
            expected = [r for r in cli.read(original) if r['method'].startswith('reserve_')]
            self.assertEqual(sorted(actual,key=key),sorted(expected,key=key))


@unittest.skipUnless(np is not None,'Simulation requires NumPy.')
class Simulation(unittest.TestCase):
    def test_frozen_selection_and_exclusion(self):
        report.verify()
        self.assertEqual(check.select(),b.read('sensitivity_choice'))
        scores,costs = b.read('screen'),b.read('grid_cost')
        for r in scores:
            if r['panel']=='XMC2016':
                r['near'] = 1
        for r in costs:
            if r['panel']=='XMC2016':
                r['added'] = 0
        held, = [r for r in b.selection(scores,costs,b.read('alternatives')) if r['held']=='XMC']
        self.assertIn(held,b.read('selection'))

    def test_stopping_and_tie(self):
        boards,cols = b.draw('STM32',42,32)
        scores = b.stopping_table('STM32')[boards,cols]
        for t,observed in b.stopping('STM32',boards,cols).items():
            self.assertEqual(observed.tolist(),[relative.observe(row.tolist(),t).boards for row in scores])
        values = np.zeros((2,48))
        values[:,0] = [9.6,9.600000000000001]
        with patch.object(b,'stopping_table',return_value=values):
            ns = b.stopping('STM32',np.arange(2)[:,None],np.arange(48))[.4]
        self.assertEqual(ns.tolist(),[24,36])

    def test_batch_equals_scalar(self):
        panel = 'XMC2016'
        boards,_ = b.draw(panel,31,4)
        pairs = b.previous.pair_values(panel)
        for n,k,rule in [(40,8,'cf'),(24,6,'t'),(46,7,'cf')]:
            estimate,masks = b.fixed(panel,boards,41,n,k,0)
            for i,trip in enumerate(estimate(rule).T):
                rows = [[x for flag,x in zip(b.PAIR_MASK,pairs[slot]) if flag&mask==flag]
                        for slot,mask in zip(boards[i,:n],masks[i,:n])]
                out = cli.calculate(rows,n,k,len(pairs),rule)
                np.testing.assert_allclose(trip,[out[key] for key in ('estimate_pct','lower_pct','upper_pct')])

    def test_billing_and_schedule_reuse(self):
        boards,cols = b.draw('STM32',5,3)
        old = b.baseline('STM32',cols,np.array([24,36,48]))
        self.assertEqual(b.invoice('STM32',old)[1].tolist(),[136,140,144])
        self.assertEqual(b.charge('STM32',old,old)['added'],0)
        extra = np.zeros_like(old)
        extra[:,47] = 511
        new = b.invoice('STM32',old|extra)
        self.assertEqual(new[2].tolist(),[b.plan.bill('STM32','base',48,int(c),9)[0] for c in new[1]])
        with self.assertRaises(ValueError):
            b.invoice('STM32',np.ones((2,49),dtype=int))
        _,base,dates = b.calendar(boards,5,30,3,3,0)
        self.assertTrue(np.array_equal(base,dates))
        self.assertEqual(b.charge('STM32',base,dates)['boards'],30)

    def test_reserve_repeated_positions(self):
        boards,_ = b.draw('STM32',33,80)
        r = b.rng('STM32',72,210)
        labels = r.integers(84,size=(len(boards),12))
        tail = r.permuted(np.broadcast_to(np.arange(36,48),labels.shape),axis=1)
        slots = np.array([model.map_slots(a,z) for a,z in zip(labels,tail)])
        self.assertTrue(np.array_equal(slots,b.slots(labels,tail)))
        cols = r.integers(36,size=labels.shape)
        bank,masks = b.reserve('STM32',boards,72,12,0)
        pairs = b.previous.pair_values('STM32')
        for i,row in enumerate(slots):
            expected = [0]*48
            values = []
            for slot,j in zip(row,cols[i]):
                expected[slot] |= int(b.PAIR_MASK[j])
                values.append(pairs[boards[i,slot]][j])
            self.assertEqual(masks[i].tolist(),expected)
            self.assertAlmostEqual(bank[0,i],fmean(values))


if __name__=='__main__':
    unittest.main()
