"""Regression checks for paired transfer studies and standard-library CLI."""
from itertools import combinations
import csv
import json
import math
from pathlib import Path
from statistics import fmean
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import interval_method as ci
import transfer48 as cli
import transfer48_method as rule
import transfer48_followup as alt

try:
    import numpy as np
    import transfer48_replay as replay
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


def read(view,**filters):
    with (rule.OUT/(view+'.csv')).open() as f:
        return [{k:cli.display.parse(v) for k,v in r.items()} for r in csv.DictReader(f)
                if all(str(v)==r[k] for k,v in filters.items())]


class Transfer(unittest.TestCase):
    def test_report_pooling_and_paired_hits(self):
        for name in ('xmc','rare','windows','nearby','uno','blind'):
            groups = {}
            rows = read(name)
            baseline = 'distinct' if name in ('uno','blind') else 'staged'
            for r in rows:
                key = tuple(r.get(k) for k in ('panel','target','stop'))
                groups.setdefault(key,{}).setdefault(r['method'],{})[r['sample']] = r
                self.assertEqual(r['near'],ci.coverage(r['hits'],r['trials'])['near'])
                self.assertLessEqual(r['hits']+r['invalid'],r['trials'])
            for methods in groups.values():
                for runs in methods.values():
                    combined = runs['pooled']
                    parts = [r for k,r in runs.items() if k!='pooled']
                    for k in ('trials','hits','gained','lost','invalid'):
                        self.assertEqual(combined[k],sum(r[k] for r in parts))
                    self.assertEqual(combined['hits']-methods[baseline]['pooled']['hits'],
                                     combined['gained']-combined['lost'])
                    for k in ('width_pp','bias_pp','rmse_pp'):
                        exponent = 2 if k=='rmse_pp' else 1
                        target = sum(r[k]**exponent*r['trials'] for r in parts)/combined['trials']
                        self.assertAlmostEqual(combined[k]**exponent,target)

    def test_general_and_rare_are_separate(self):
        rare, = read('rare',method='shared',sample='pooled')
        self.assertEqual((rare['proposed'],rare['trials'],rare['near']),(24000000,95728,1))
        for panel in ('XMC2016','XMC2015'):
            rows = read('xmc',panel=panel,method='shared',sample='pooled')
            for t in rule.prev.PREFIX:
                by_stop = {r['stop']:r for r in rows if r['target']==t}
                self.assertEqual(by_stop['all']['trials'],2000000)
                self.assertEqual(sum(by_stop[k]['trials'] for k in (24,36,48)),2000000)
                self.assertEqual(by_stop['early']['hits'],by_stop[24]['hits']+by_stop[36]['hits'])
                if panel=='XMC2015' and t==.5:
                    self.assertEqual((by_stop[48]['trials'],by_stop[48]['near']),(7886,0))
                    by_stop[48] = rare
                self.assertTrue(all(r['near'] for r in by_stop.values()))
            width = lambda m:fmean(r['width_pp'] for r in read('xmc',panel=panel,method=m,
                                                               stop='all',sample='pooled'))
            self.assertLess(width('shared'),width('stable512'))
            self.assertLess(width('shared'),width('staged'))

    def test_charges(self):
        rows = read('cost')
        for r in rows:
            self.assertLessEqual(r['peak'],48)
            if r['method']=='shared':
                self.assertIn(dict(r,method='staged'),rows)

    def test_stress_failures_are_retained(self):
        self.assertFalse(any(r['near'] for r in read('windows',sample='pooled',method='shared',stop='all')))
        nearby = read('nearby',sample='pooled',method='nearby')
        for k in ('all','early'):
            self.assertEqual(sum(r['near'] for r in nearby if r['stop']==k),24)
        self.assertEqual(sum(r['near'] for r in nearby if r['stop'] in (24,36,48)),55)
        old,*parts = read('exposure')
        self.assertEqual((old['hits'],old['trials']),(415401,600000))
        self.assertEqual(sum(r['hits'] for r in parts),old['hits'])
        rows = {r['panel']:r for r in read('uno',sample='pooled',method='screen')}
        self.assertEqual(len(rows),14)
        for p,r in rows.items():
            self.assertEqual(r['near'],int(p!='StaleLabels'))
            self.assertEqual(r['peak'],10)
            self.assertLessEqual(r['records'],47.5)
            if p.startswith('OneBoard') or p=='Swap2and7':
                # The comparator changes under the swap, including paired gains and losses.
                for k in ('trials','hits','width_pp','rmse_pp','records','bias_pp'):
                    self.assertAlmostEqual(r[k],rows['Temperature'][k])
        stale, = read('blind',sample='pooled',method='blind',panel='StaleLabels')
        self.assertEqual((stale['near'],stale['records']),(1,47))
        self.assertLess(stale['width_pp'],2.067)

    def test_blind_balance_and_degenerate(self):
        plan = list(alt.blocks(42))
        self.assertEqual(len({i for i,_ in plan}),10)
        self.assertEqual(sum(len(p) for _,p in plan),47)
        for pair in combinations(range(1,10),2):
            self.assertIn(sum(set(pair)<=set(p) for _,p in plan),(2,3))
        zero = [[0]*math.comb(len(g),2) for g in alt.BLOCKS]
        zero[0][:3] = [40]*3
        with self.assertRaises(ValueError):
            alt.blind_interval(zero,42)

    def test_screen_and_reuse(self):
        data = json.loads((ROOT/'examples/transfer48_screen.json').read_text())
        stage = {'levels':data['levels']}
        first = cli.screen(stage,42)
        self.assertEqual(first[0]['positions'],[1,7])
        self.assertEqual(len(first),10)
        stage['ab'] = data['ab']
        self.assertEqual(len(cli.screen(stage,42)),3)
        stage['third'] = data['third']
        plan = cli.screen(stage,42)
        self.assertEqual(len(plan),11)
        selected = plan[0]['slot']
        self.assertNotIn(selected,[x['slot'] for x in plan[1:]])
        self.assertEqual(len({x['slot'] for x in plan[1:]}),5)
        self.assertAlmostEqual(cli.screen(data,42)[0]['verification_pct'],3.7205)
        data['pairs'][0][0] += .01
        with self.assertRaises(ValueError):
            cli.screen(data,42)
        with self.assertRaises(ValueError):
            cli.screen(dict(levels=[1]*9),42)
        self.assertAlmostEqual(fmean(rule.control(i,j) for i,j in rule.prev.WARM),0)

    def test_offline_cli(self):
        for args in (['--view','rare','--method','shared'],
                     ['--method','blind','--seed','42','--input','examples/transfer48_blind.json'],
                     ['--method','shared','--total','143','--stop','48','--target-rmse','.5',
                      '--input','examples/precision48_prefix.json']):
            p = subprocess.run([sys.executable,'-BS','src/transfer48.py','--format','json',*args],
                               cwd=ROOT,capture_output=True,text=True,check=True)
            self.assertEqual(len(json.loads(p.stdout)),1)
        with self.assertRaises(ValueError):
            rule.parameters(144,.4,42)
        with self.assertRaises(ValueError):
            rule.interval([dict(mean_pct=2,mismatches=257)]*24,143,.5,36)

    @unittest.skipIf(np is None,'Simulation checks use NumPy')
    def test_scalar_vector_parity(self):
        replay.verify()
        paired = [[1,2],[4,3],[3,5],[1,3],[2,6]]
        interval = rule.thermal([4]*36,paired)
        c,w = replay.uno.combine(4,np.array([paired]))
        self.assertAlmostEqual(interval['lower_pct'],c[0]-w[0])
        self.assertAlmostEqual(interval['upper_pct'],c[0]+w[0])
        frame = np.linspace(2,7,143)
        boards = np.tile(np.arange(48),(3,1))
        stops = np.array([24,36,48])
        for t,n in rule.prev.PREFIX.items():
            bank = replay.study.intervals(frame,boards,1,t,stops)
            rng = np.random.default_rng([1,len(frame),n,901])
            y = frame[boards[:,:n]]
            counts = np.zeros_like(y,dtype=int)
            last = 0
            for m in (40,256,512,640):
                counts += rng.binomial(m-last,y/100)
                last = m
                for i,k in enumerate(stops.tolist()):
                    if rule.parameters(len(frame),t,k)[0]==m:
                        data = [dict(mean_pct=float(v),mismatches=int(x)) for v,x in zip(y[i],counts[i])]
                        out = rule.interval(data,len(frame),t,k)
                        np.testing.assert_allclose(bank['shared'][:,i]+frame.mean(),
                            [out[key] for key in ('verification_pct','lower_pct','upper_pct')],atol=1e-12,rtol=0)
