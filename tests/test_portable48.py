"""Audit accounting, coverage, reproducibility and CLI parity."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

import portable48 as cli
import portable48_method as m
import portable48_rules as rules
import portable48_lean as lean
import portable48_budget as budget
import interval_method as ci

try:
    import numpy as np
    import portable48_confirm as verify
    import portable48_fit as fit
    import portable48_uno as uno
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


def read(name,**kw):
    with (m.OUT/(name+'.csv')).open() as f:
        return [{k:cli.parse(v) for k,v in row.items()} for row in csv.DictReader(f)
                if all(row[k]==str(v) for k,v in kw.items())]


class Portable(unittest.TestCase):
    def cmd(self,*args,data=None,code=0):
        r = subprocess.run([sys.executable,'-BS',str(ROOT/'src/portable48.py'),*args,'--format','json'],
                           input=json.dumps(data),capture_output=True,text=True)
        self.assertEqual(r.returncode,code,r.stderr)
        if not code:
            return json.loads(r.stdout)
        self.assertNotIn('Traceback',r.stderr)

    def test_diagnosis(self):
        d = read('diagnosis')
        self.assertEqual([r['hits'] for r in d],[487933,512008,563671,570303])
        self.assertEqual((d[0]['low_miss'],d[0]['high_miss']),(105515,6552))
        for r in d:
            self.assertEqual(r['trials'],r['hits']+r['low_miss']+r['high_miss'])
        self.assertGreater(d[2]['coverage_pct'],d[1]['coverage_pct'])

    def test_scope_and_schedule(self):
        self.assertEqual(rules.route(84,True),'impute')
        self.assertEqual(rules.route(84),'six')
        self.assertEqual([lean.select(143,t) for t in (.5,.4,.3,.2)],
                         ['economy','economy','prefix30','prefix36'])
        self.assertEqual(budget.choose(143,.2),'prefix30')
        self.assertEqual(rules.route(10),'sample4')
        with self.assertRaises(ValueError):
            rules.route(143,True)
        for key,(n,bits) in rules.BITS.items():
            rows = list(rules.plan(key,143,3,200))
            self.assertEqual(len(rows),n*bits)
            self.assertEqual(max(x['board_slot'] for x in rows),n)
            self.assertTrue(all(0<=x['bit_index']<200 and 1<=x['position_a']<x['position_b']<=9 for x in rows))
        self.assertTrue(all(max(r['position_b'],r['position_a'])<=3 for r in m.bit_plan(143,24,48,10,4,3)))

    def test_aggregate_rules(self):
        def cells(flag,stop):
            return [r for r in read('check',sample='pooled',stop=stop)
                    if (r['method']=='fixed46' if flag=='fixed46' else r[flag])]
        for flag,passed in [('fixed46',23),('primary',28),('budget',27)]:
            for stop,expected in [('all',28),('early',passed)]:
                rows = cells(flag,stop)
                self.assertEqual(len({(r['panel'],r['target']) for r in rows}),28)
                self.assertEqual(len(rows),28)
                self.assertEqual(sum(r['near'] for r in rows),expected)
                for r in rows:
                    self.assertEqual(ci.coverage(r['hits'],r['trials'])['near'],r['near'])
                    self.assertEqual(r['origin']=='rare',stop=='early' and r['panel']=='STM32' and r['target']==.2)
        rows = [r for r in read('lean',sample='pooled') if r['method']!='fixed46']
        self.assertEqual(sum(r['near'] for r in rows if r['stop'] in ('all','early')),8)
        self.assertTrue(any(not r['near'] for r in rows))

    def test_charges(self):
        for view in ('cost','rare_cost','followup_cost','replay_cost','check_cost','lean_cost'):
            for r in read(view,sample='pooled'):
                self.assertLessEqual(r['peak'],48)
                self.assertLessEqual(r['boards'],r['peak'])
                self.assertAlmostEqual(r['added'],r['cost']-r['before_cost'],places=6)
                self.assertGreaterEqual(r['added'],0)
                if r['method'] in ('impute','reuse'):
                    self.assertEqual(r['added'],0)
        for r in read('small',sample='pooled',method='sample4'):
            other, = read('small',sample='pooled',panel=r['panel'],method='stratified4')
            self.assertEqual((r['records'],r['cycles']),(other['records'],other['cycles']))
            self.assertLessEqual(r['peak'],r['total'])
            self.assertEqual(r['near'],int(r['panel']!='Temperature'))

    def test_refuse_invalid(self):
        for data in ([13]*24,[True]*24,[-1]+[2]*23,[57]+[2]*23):
            with self.assertRaises(ValueError):
                m.bit_interval(data,143,24,56)
        self.cmd('--scores','-','--total','143',data=[3]*36,code=2)
        self.cmd('--scores','-','--total','10',data=[[3]*4]*9,code=2)
        self.cmd('--schedule','--total','10','--seed','1',code=2)
        self.cmd('--scores','-','--total','50',data=[[3]*14]*24,code=2)
        self.cmd('--schedule','--total','143','--policy','lean','--seed','10',code=2)

    def test_cli_offline(self):
        rows = self.cmd('--view','check','--policy','primary','--stop','early')
        self.assertEqual(len(rows),28)
        self.assertEqual(self.cmd(),rows)
        self.assertEqual(len(self.cmd('--schedule','--method','stratified4','--total','8','--seed','123')),32)
        plan = self.cmd('--schedule','--total','8','--seed','123','--addresses','8192')
        self.assertEqual(len(plan),32)
        self.assertTrue(all(len(x['bit_indices'])==128 and max(x['bit_indices'])<8192 for x in plan))
        self.assertEqual(plan,self.cmd('--schedule','--total','8','--seed','123','--addresses','8192'))
        data = [[2,3,4,5] for _ in range(8)]
        row, = self.cmd('--scores','-','--total','8',data=data)
        self.assertAlmostEqual(row['verification_pct'],350/128)
        obs = list(budget.by_pair_plan(8,3,10))
        self.assertEqual(len(obs),36)
        self.assertTrue(all(len(set(x['boards']))==3 for x in obs))

    def test_live_avoids_calibration(self):
        with patch.object(rules.conditional,'calibration',side_effect=AssertionError), \
             patch.object(cli.taltech,'read_csv',side_effect=AssertionError):
            for name,(n,bits) in rules.BITS.items():
                self.assertGreater(rules.estimate(name,143,list(i%5 for i in range(n)))['width_pp'],0)
            self.assertGreater(rules.estimate('six',50,[[i]*15 for i in range(24)])['width_pp'],0)
            cal = dict(prefix=[1]*24,order=list(range(1,10)),remaining=list(range(24)),early_pairs=[1]*8)
            self.assertGreater(rules.estimate('impute',84,cal)['width_pp'],0)

    @unittest.skipIf(np is None,'NumPy required for the simulation')
    def test_simulation_parity(self):
        verify.verify()
        for name,(n,bits) in rules.BITS.items():
            counts = [i%7 for i in range(n)]
            result = rules.estimate(name,143,counts)
            triple,bad = fit.calc(100*np.array([counts])/bits,bits,143)
            self.assertFalse(bad.any())
            np.testing.assert_allclose([result[k] for k in ('verification_pct','lower_pct','upper_pct')],triple[:,0])
        rows = [[i%6,3,7] for i in range(36)]
        result = budget.by_pair_interval(rows,10,3)
        center,half = verify.pair_stats(np.asarray([rows]),10)
        self.assertAlmostEqual(result['upper_pct'],float((center+half)[0]))
        rows = [[i%4,3,7,1] for i in range(10)]
        center,half = uno.stratified(100*np.array([rows])/128)
        result = rules.estimate('sample4',10,rows)
        self.assertAlmostEqual(result['lower_pct'],float((center-half)[0]))

    @unittest.skipIf(np is None,'NumPy required for the simulation')
    def test_address_alignment(self):
        def data(ids):
            return ''.join(f'{i},{i%2},0,0,0,0,0,0,0,\n' for i in ids).encode()
        addresses = list(range(665,1689))
        np.testing.assert_equal(uno.record(data(addresses)),uno.record(data(reversed(addresses))))
        with self.assertRaises(ValueError):
            uno.record(data(addresses[:-1]+[665]))
