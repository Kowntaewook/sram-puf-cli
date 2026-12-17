"""Check frozen sets, paired differences, and the CLI against the replay."""
from collections import defaultdict
from decimal import Decimal
import json
from pathlib import Path
import random
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import boot
import early
import early_adjustment as rule
import early_study as study
import joint_refinement as old
import relative
import round_adjustment as rank
import tail_adjustment as tail

ORDER = [3,4,5,7,2,6,8,1,9]
EXAMPLE = ROOT/'examples/joint_scores.json'


class EarlyRule(unittest.TestCase):
    def test_stop_and_translation(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        def stream():
            yield from values
            self.fail('Read past stop')
        x,a = rule.observe(stream(),.4,9,ORDER)
        y,b = rule.observe([v+2 for v in values]+[55]*24,.4,9,ORDER)
        self.assertEqual((x.boards,y.boards,a.reason),(24,24,'bound'))
        self.assertEqual(a,b)
        self.assertAlmostEqual(y.mean-x.mean,2)
        self.assertAlmostEqual(x.mean-a.shift,3.9479096079494234)
        self.assertEqual(rule.observe([5]*24,.4,9,ORDER),old.observe([5]*24,.4,9,ORDER))
        for ref in (9,101):
            self.assertEqual(rule.individual(values,ref,.4),old.individual(values,ref,.4))

    def test_order_mismatch_and_previous_increment(self):
        values = json.loads(EXAMPLE.read_text())
        ticks = list(map(relative.ticks,values))
        x,a = old.observe(values,.4,9,ORDER)
        self.assertEqual(a.reason,'scheduled')
        self.assertEqual(rank.concentration(ticks)[1],ORDER.index(1))
        for reason in ('scheduled','round'):
            previous = rank.Decision(reason,a.shift,a.strength,a.baseline,a.weight)
            b,control = rule.revise(ticks,x,9,tail.history(),rank.excess(),0,previous)
            self.assertEqual((b.reason,b.weight,b.shift),('unconfirmed',0,b.baseline))
            self.assertAlmostEqual(control-b.shift,a.shift-a.baseline)
        for reason in ('upper','outside'):
            previous = rank.Decision(reason,a.shift,a.strength,a.baseline,a.weight)
            self.assertEqual(rule.revise(ticks,x,9,tail.history(),rank.excess(),0,previous),
                             (previous,a.shift))

    def test_late_stops_and_invalid_inputs(self):
        for low,n in ((4,36),(2,48),(1,48)):
            data = [10,10.4,10.8,11.2]*12
            random.Random(7).shuffle(data)
            data[0] = low
            x,a = rule.observe(data,.2,9,ORDER)
            self.assertEqual(x.boards,n)
            self.assertEqual((x,a),old.observe(data,.2,9,ORDER))
        for ref,order in ((101,ORDER),(9,[1]*9),(9,list(range(9)))):
            with self.assertRaises(ValueError):
                rule.individual([5]*24,ref,.4,order)
        for bad in ([1]*25,[float('inf')]*24,[True]*24):
            with self.assertRaises(ValueError):
                rule.individual(bad,9,.4,ORDER)

    def test_predictions_match_study(self):
        panel = boot.load_scores('XMC2016')['no_first']
        flat = [v for row in panel for v in row]
        rng = random.Random(123)
        for indices,slot in study.prior.assignments(len(panel),123,60):
            rng.sample(range(len(panel)),48)
            order = rng.sample(range(1,10),9)
            values = [flat[i] for i in indices]
            path = list(map(relative.ticks,values))
            x,a,b,control = study.estimate(path,9,.3,tail.history(),rank.excess(),slot)
            self.assertEqual((x,a),old.observe(values,.3,9,order))
            self.assertEqual((x,b),rule.observe(values,.3,9,order))
            for d in (b.shift,control):
                self.assertTrue(rule.in_range(x,d))


class EarlyResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lock = study.verify()
        cls.baseline,cls.flags = study.baseline()
        cls.tables = {s:early.read(s) for s in (*study.SAMPLES,'causes')}

    def test_frozen_membership(self):
        rows = self.tables['main']
        R,E,F = [{study.key(r) for r in rows if r[tag]} for tag in ('rmse17','exceed23','focus29')]
        self.assertEqual((len(R),len(E),len(R&E),len(R|E)),(17,23,2,38))
        self.assertEqual((len(F),len(F&R),len(F&E),len(F|R|E)),(29,0,3,64))
        historical = {k for (s,k),row in self.baseline.items() if s=='main' and row['group']=='exceed23'}
        self.assertEqual((len(historical),len(historical&E)),(23,11))
        for s in study.REPLAYS:
            self.assertEqual({study.key(r):{tag:r[tag] for tag in ('rmse17','exceed23','focus29')}
                              for r in self.tables[s]},self.flags)

    def test_replay_and_plan(self):
        audit = []
        expected = {(m['sample'],study.key(m)):m for m,_,_ in study.jobs(self.lock,self.flags,audit)}
        self.assertEqual(len(expected),2668)
        self.assertEqual(sum(m['trials'] for m in expected.values()),51120000)
        self.assertEqual(sum(r['status']=='included' for r in audit),39)
        self.assertEqual(early.read('audit'),audit)
        for sample in study.SAMPLES:
            for r in self.tables[sample]:
                meta = expected.pop((sample,study.key(r)))
                self.assertEqual(meta,{k:r[k] for k in meta})
                study.validate(r,self.baseline)
                if sample=='check':
                    self.assertEqual(r['seed'],20261226)
                    self.assertEqual(r['trials'],50000 if any(self.flags[study.key(r)].values()) else 10000)
                if sample=='precision':
                    self.assertEqual((r['seed'],r['trials']),(20261228,50000))
                if r['reference']==101:
                    for metric in ('_rmse_pp','_exceed_pct'):
                        self.assertEqual(r['joint'+metric],r['early'+metric])
                for m in ('midpoint','joint'):
                    self.assertAlmostEqual(100*(r[m+'_saved']-r[m+'_created'])/r['trials'],r[m+'_gain_pp'])
        self.assertFalse(expected)

    def test_cause_totals(self):
        groups = defaultdict(list)
        for p in self.tables['causes']:
            groups[study.key(p)].append(p)
        self.assertEqual(len(groups),38)
        for r in early.saved('union38'):
            parts = groups.pop(study.key(r))
            self.assertEqual(sum(p['count'] for p in parts),r['trials'])
            self.assertAlmostEqual(sum(p['loss_vs_midpoint_pp2'] for p in parts),
                                   r['joint_rmse_pp']**2-r['midpoint_rmse_pp']**2,places=12)
            self.assertAlmostEqual(sum(p['gain_vs_joint_pp2'] for p in parts),r['joint_gain_pp2'],places=12)
            net = sum(p['joint_created_low']+p['joint_created_high']-p['joint_saved'] for p in parts)
            self.assertAlmostEqual(100*net/r['trials'],r['joint_exceed_pct']-r['midpoint_exceed_pct'])
            for tag in ('created','saved'):
                self.assertEqual(sum(p['early_'+tag] for p in parts),r['joint_'+tag])
        self.assertFalse(groups)
        self.assertEqual(sum('|' in (r['exceed23_reason'] or '') for r in early.read('focus')),3)

    def test_saved_reports_and_freeze(self):
        for name,rows in study.reports(self.tables).items():
            self.assertEqual((study.OUT/(name+'.csv')).read_bytes(),study.t.csv_bytes(rows))
        self.assertEqual(json.loads((study.OUT/'spec.json').read_text()),
                         dict(freeze=study.FREEZE,hashes=study.HASHES))

    def test_losses_and_retained_advantage(self):
        for sample in study.REPLAYS:
            focus = early.saved('focus29',sample)
            self.assertTrue(all(r['early_rmse_pp']<r['midpoint_rmse_pp']-1e-12 for r in focus))
            if sample in study.prior.SAMPLES:
                for r in focus:
                    previous = self.baseline[sample,study.key(r)]
                    self.assertLess(r['early_rmse_pp'],float(previous['balanced_rmse_pp']))
            for metric in ('_rmse_pp','_exceed_pct'):
                self.assertLess(sum(r['early'+metric] for r in focus),sum(r['joint'+metric] for r in focus))
        rows = early.saved('changed')
        self.assertEqual(sum(r['rmse_change']=='resolved' for r in rows),17)
        self.assertEqual(sum(r['early_rmse_pp']<r['midpoint_rmse_pp']-1e-12 for r in rows),340)
        for name,n in (('resolved',17),('retained',6),('new',1)):
            self.assertEqual(sum(r['exceed_change']==name for r in rows),n)
        self.assertEqual(len(early.saved('new-loss')),1)
        self.assertEqual(sum(r['early_exceed_pct']<r['joint_exceed_pct'] for r in early.saved('exceed23')),21)
        self.assertEqual(sum(r['early_exceed_pct']>r['joint_exceed_pct'] for r in early.saved('exceed23')),0)

    def test_equal_trials_and_stress(self):
        for sample,expected in (('precision',(20,0,28,19)),('stress',(20,8,8,10))):
            rows = early.saved('changed' if sample=='precision' else 'all',sample)
            counts = tuple(sum(r[m+k]>r['midpoint'+k]+1e-12 for r in rows)
                           for k in ('_rmse_pp','_exceed_pct') for m in ('joint','early'))
            self.assertEqual(counts,expected)
            self.assertEqual({r['trials'] for r in rows},{50000 if sample=='precision' else 10000})
            for metric in ('_rmse_pp','_exceed_pct'):
                self.assertLess(sum(r['early'+metric] for r in rows),sum(r['joint'+metric] for r in rows))

    def test_cli(self):
        def call(*args):
            return subprocess.run([sys.executable,'-BS',str(ROOT/'src/early.py'),*args],
                                  text=True,capture_output=True)
        prediction = call('--scores',str(EXAMPLE),'--reference','9','--order',*map(str,ORDER),'--format','json')
        self.assertEqual(json.loads(prediction.stdout)[0]['reason'],'bound')
        self.assertNotEqual(call('--scores',str(EXAMPLE),'--reference','101','--order',*map(str,ORDER)).returncode,0)
        self.assertNotEqual(call('--view','exceed23','--sample','stress').returncode,0)
        self.assertEqual(len(json.loads(call('--view','exceed23','--sample','check','--format','json').stdout)),23)
        self.assertIn('joint_created_low',call('--view','causes','--format','csv').stdout)


if __name__=='__main__':
    unittest.main()
