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
import evidence
import evidence_adjustment as rule
import evidence_study as study
import early_adjustment as old
import math
import statistics
import relative
import round_adjustment as rank
import tail_adjustment as tail

ORDER = [3,4,5,7,2,6,8,1,9]
EXAMPLE = ROOT/'examples/joint_scores.json'


class Rule(unittest.TestCase):
    def test_stop_and_translation(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        def stream():
            yield from values
            self.fail('Read past stop')
        x,a = rule.observe(stream(),.4,9,ORDER)
        y,b = rule.observe([v+2 for v in values]+[55]*24,.4,9,ORDER)
        self.assertEqual((x.boards,y.boards,a.reason),(24,24,'constrained'))
        self.assertEqual(a,b)
        self.assertAlmostEqual(y.mean-x.mean,2)
        self.assertAlmostEqual(x.mean-a.shift,3.8635163127335095)
        self.assertEqual(rule.observe([5]*24,.4,9,ORDER),old.observe([5]*24,.4,9,ORDER))
        for ref in (9,101):
            self.assertEqual(rule.individual(values,ref,.4),old.individual(values,ref,.4))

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

    def test_dispersion_and_margin(self):
        rng = random.Random(17)
        for slot in range(9):
            v = rng.sample(range(10,300),24)
            mask = rank.MASKS[slot]
            hi = sorted(x for j,x in enumerate(v) if mask[j%12])
            lo = sorted(x for j,x in enumerate(v) if not mask[j%12])
            def mad(a):
                return statistics.median(abs(x-statistics.median(a)) for x in a)
            gap = hi[2]-lo[11]
            margin,support = rule.separation(v,slot)
            self.assertEqual(rule.dispersion(hi),mad(hi))
            self.assertEqual(rule.dispersion(lo),mad(lo))
            self.assertEqual(margin,min(1,max(0,gap/mad(hi))))
            self.assertTrue(0<=support<=1)
        self.assertEqual(rule.separation([2]*24,0),(0.,0.))
        self.assertEqual(rule.separation([2+int(v) for v in rank.MASKS[0]]*2,0),(1.,0.))

    def test_repeat_equality(self):
        for sign in (1,-1):
            values = [10+sign*(z-5) for z in [5]*12+[6]*11+[7]]
            path = list(map(relative.ticks,values))
            x = relative.observe_ticks(path,.4)
            self.assertEqual((x.boards,x.iqr),(24,1.))
            for reason in ('shape','outside','upper'):
                a = rank.Decision(reason,sign*.03)
                self.assertEqual(rule.revise(path,x,9,0,a,tail.history().width),(a,a.shift))

    def test_assignment_translation_and_cli_parity(self):
        panel = boot.load_scores('XMC2016')['no_first']
        flat = [v for row in panel for v in row]
        rng = random.Random(675)
        actions = set()
        for idx,slot in study.paired.assignments(len(panel),675,350):
            rng.sample(range(len(panel)),48)
            order = rng.sample(range(1,10),9)
            values = [flat[i] for i in idx]
            path = list(map(relative.ticks,values))
            x,a,b,base,cap = study.predict(path,9,.4,slot)
            self.assertEqual((x,b),rule.observe(values,.4,9,order))
            self.assertEqual((x,a),old.observe(values,.4,9,order))
            moved = study.predict([z+2*relative.SCALE for z in path],9,.4,slot)
            self.assertEqual(moved[1:],(a,b,base,cap))
            self.assertAlmostEqual(moved[0].mean-x.mean,2.)
            for d in (a.shift,b.shift,base,cap):
                self.assertTrue(old.in_range(x,d))
            actions.add(b.reason)
            if b.reason=='discordant':
                self.assertEqual(b.shift,a.shift*2/3)
            elif b.reason=='separated':
                self.assertLess(b.shift,a.shift)
            elif b.reason=='constrained':
                self.assertTrue(a.shift<b.shift<=a.baseline)
        scores = [4.39,4.19,5.11,4.76,4.64,5.31,5.35,5.05,5.08,5.14,5.51,5.2,
                  5.17,5.18,4.5,5.41,5.31,5.17,4.37,4.8,5.27,4.42,4.94,5.33]
        order = list(range(1,10))
        x,b = rule.observe(scores,.4,9,order)
        _,a = old.observe(scores,.4,9,order)
        self.assertEqual(b.reason,'discordant')
        self.assertEqual(b.shift,a.shift*2/3)
        path = list(map(relative.ticks,scores))
        x2,_,b2,_,_ = study.predict(path,9,.4,0)
        self.assertEqual((x,b),(x2,b2))
        self.assertEqual(b,study.predict([z+2*relative.SCALE for z in path],9,.4,0)[2])
        actions.add(b.reason)
        self.assertTrue({'constrained','separated','discordant'}<=actions,actions)

    def test_batch_matches_separate_targets(self):
        rows = []
        for i,target in enumerate((.5,.4,.3,.2)):
            rows.append(dict(panel='XMC2016',reference=9,scenario='original',family='original',
                             sample='test',seed=512,trials=100+10*i,target_rmse_pp=target))
        panel = boot.load_scores('XMC2016')['no_first']
        truth = study.correction.nine_mean(panel)
        together = study.evaluate((rows,panel,truth))
        self.assertEqual(together,[study.evaluate(([r],panel,truth))[0] for r in rows])
        self.assertTrue(any(r['n36'] for r,_ in together))
        self.assertTrue(any(r['n48'] for r,_ in together))


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lock = study.verify()
        cls.old,cls.flags = study.baseline()
        cls.tables = {name:evidence.read(name) for name in (*study.SAMPLES,'causes')}

    def test_plan_and_replay(self):
        audit = []
        jobs = list(study.jobs(self.lock,self.flags,audit))
        self.assertEqual(len(jobs),3300)
        self.assertEqual(sum(m['trials'] for m,_,_ in jobs),62720000)
        self.assertEqual(evidence.read('audit'),audit)
        self.assertEqual(sum(r['status']=='included' for r in audit),26)
        expected = {(m['sample'],study.key(m)):m for m,_,_ in jobs}
        self.assertEqual(len(expected),len(jobs))
        for sample in study.SAMPLES:
            for r in self.tables[sample]:
                meta = expected.pop((sample,study.key(r)))
                self.assertEqual(meta,{k:r[k] for k in meta})
                study.validate(r,self.old)
                for m in ('early','midpoint'):
                    a,b,n = r[m+'_saved'],r[m+'_created'],r['trials']
                    self.assertAlmostEqual(r[m+'_gain_pp'],100*(a-b)/n)
                    self.assertAlmostEqual(r[m+'_mcse_pp'],100*math.sqrt(((a+b)/n-((a-b)/n)**2)/(n-1)))
                if r['reference']==101:
                    self.assertEqual(r['early_rmse_pp'],r['evidence_rmse_pp'])
                    self.assertEqual(r['early_exceed_pct'],r['evidence_exceed_pct'])
        self.assertFalse(expected)

    def test_fixed_keys(self):
        def keys(sample,tag):
            return {study.key(r) for r in self.tables[sample] if r[tag]}
        main = keys('main','main7')
        first,second = (keys('stress',tag) for tag in ('stress8','stress10'))
        self.assertEqual((len(main),len(main&keys('main','focus29'))),(7,2))
        self.assertEqual((len(first),len(second),len(first&second),len(first|second)),(8,10,3,15))
        for sample in study.MAIN:
            self.assertEqual(keys(sample,'main7'),main)
            self.assertEqual(keys(sample,'focus29'),keys('main','focus29'))
        self.assertEqual(first,keys('recheck','stress8'))
        self.assertEqual(second,keys('recheck','stress10'))
        self.assertEqual(len(evidence.read('focus')),22)

    def test_causal_decomposition(self):
        groups = defaultdict(list)
        ids = []
        for p in self.tables['causes']:
            groups[p['sample'],study.key(p)].append(p)
            self.assertAlmostEqual(p['base_loss_pp2']+p['round_loss_pp2'],p['loss_vs_midpoint_pp2'])
            events = [int(v) for v in p['early_created_trials'].split('|') if v]
            self.assertEqual(len(events),p['early_low']+p['early_high'])
            if p['sample']=='stress' and p['panel']=='SRAM_1024x32_m16':
                ids.extend(events)
        self.assertEqual((len(ids),len(set(ids))),(17,3))
        self.assertEqual(len(groups),22)
        for sample in ('main','stress'):
            for r in self.tables[sample]:
                if not any(r[k] for k in ('main7','stress8','stress10')):
                    continue
                parts = groups.pop((sample,study.key(r)))
                self.assertEqual(sum(p['count'] for p in parts),r['trials'])
                self.assertAlmostEqual(sum(p['base_loss_pp2'] for p in parts),
                                       r['base_rmse_pp']**2-r['midpoint_rmse_pp']**2,places=12)
                self.assertAlmostEqual(sum(p['round_loss_pp2'] for p in parts),
                                       r['early_rmse_pp']**2-r['base_rmse_pp']**2,places=12)
                self.assertAlmostEqual(sum(p['gain_vs_early_pp2'] for p in parts),r['early_gain_pp2'],places=12)
                net = sum(p['early_low']+p['early_high']-p['early_saved'] for p in parts)
                self.assertAlmostEqual(100*net/r['trials'],r['early_exceed_pct']-r['midpoint_exceed_pct'])
                for tag in ('created','saved'):
                    self.assertEqual(sum(p['evidence_'+tag] for p in parts),r['early_'+tag])
        self.assertFalse(groups)

    def test_saved_reports_and_freeze(self):
        for name,rows in study.reports(self.tables).items():
            self.assertEqual((study.OUT/(name+'.csv')).read_bytes(),study.t.csv_bytes(rows))
        self.assertEqual(json.loads((study.OUT/'spec.json').read_text()),
                         dict(freeze=study.FREEZE,hashes=study.HASHES))

    def test_development_goals(self):
        for sample,view,n,limit in [('main','changed',340,7),('main','focus29',29,3),
                                    ('stress','all',156,10)]:
            rows = evidence.saved(view,sample)
            self.assertEqual(len(rows),n)
            self.assertTrue(all(r['evidence_rmse_pp']+1e-12<r['midpoint_rmse_pp'] for r in rows))
            self.assertLess(sum(r['evidence_exceed_pct']>r['midpoint_exceed_pct'] for r in rows),limit)
            for metric in ('_rmse_pp','_exceed_pct'):
                self.assertLess(sum(r['evidence'+metric] for r in rows),sum(r['early'+metric] for r in rows))

    def test_frozen_repeats_and_new_curve(self):
        for sample in study.MAIN:
            rows = evidence.saved('changed',sample)
            self.assertEqual(sum(r['evidence_rmse_pp']+1e-12<r['midpoint_rmse_pp'] for r in rows),340)
        for sample,view,n,old,new in [('replica','changed',20000,16,15),
                                      ('recheck','all',20000,10,10),('curve','all',10000,5,4)]:
            rows = evidence.saved(view,sample)
            self.assertEqual({r['trials'] for r in rows},{n})
            for method,expected in (('early',old),('evidence',new)):
                self.assertEqual(sum(r[method+'_exceed_pct']>r['midpoint_exceed_pct'] for r in rows),expected)
        for subset in ('changed','all'):
            sample = 'main' if subset=='changed' else 'stress'
            panels = [r for r in evidence.read('panels') if r['sample']==sample and r['subset']==subset]
            total = sum(r['conditions'] for r in panels if r['panel']!='without_XMC2016')
            self.assertEqual(total,len(evidence.saved(subset,sample)))
            other, = [r for r in panels if r['panel']=='without_XMC2016']
            self.assertGreater(other['rmse_delta_pp'],0)
            self.assertGreater(other['exceed_delta_pp'],0)

    def test_cli(self):
        def call(*args):
            return subprocess.run([sys.executable,'-BS',str(ROOT/'src/evidence.py'),*args],
                                  text=True,capture_output=True)
        data = call('--scores',str(EXAMPLE),'--reference','9','--order',*map(str,ORDER),'--format','json')
        self.assertEqual(json.loads(data.stdout)[0]['reason'],'constrained')
        self.assertNotEqual(call('--view','stress8','--sample','replica').returncode,0)
        self.assertEqual(len(json.loads(call('--view','stress8','--format','json').stdout)),8)
        self.assertEqual(len(json.loads(call('--view','main7','--sample','replica','--format','json').stdout)),7)
        self.assertIn('early_created_trials',call('--view','causes','--sample','stress','--format','csv').stdout)


if __name__=='__main__':
    unittest.main()
