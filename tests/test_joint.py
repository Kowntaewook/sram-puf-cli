"""Check permutation metadata, both endpoints and the frozen cohorts."""
from collections import defaultdict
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
import balanced_adjustment as previous
import boot
import joint
import joint_adjustment as first
import joint_refinement as final
import joint_study as study
import relative
import round_adjustment as rank
import tail_adjustment as tail

ORDER = [3,4,5,7,2,6,8,1,9]
EXAMPLE = ROOT/'examples/joint_scores.json'


class JointRule(unittest.TestCase):
    def test_recorded_position(self):
        source = boot.load_scores('XMC2015')['no_first']
        loc = [statistics.mean(v for row in source for tri,v in zip(boot.TRIPLES,row) if i in tri)
               for i in range(9)]
        self.assertEqual(loc.index(max(loc)),0)
        rng,check = random.Random(20261216),random.Random(20261216)
        data = boot.load_scores('XMC2016')['no_first']
        for n in range(100):
            boards,cols = boot.draw(rng,len(data))
            self.assertEqual(boards,check.sample(range(len(data)),48))
            order = check.sample(range(1,10),9)
            self.assertEqual(study.design_slot(cols),first.anchor(order))
            if n==12:
                self.assertEqual(order,ORDER)
                self.assertEqual([data[b][i] for b,i in zip(boards,cols)][:24],json.loads(EXAMPLE.read_text()))

    def test_gate_translation_and_prefix(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        def stream():
            yield from values
            self.fail('Read past the stop')
        x,a = final.observe(stream(),.4,9,ORDER)
        y,b = final.observe([v+2 for v in values]+[12]*24,.4,9,ORDER)
        self.assertEqual(a,b)
        self.assertEqual((x.boards,y.boards,a.reason),(24,24,'scheduled'))
        self.assertAlmostEqual(y.mean-x.mean,2)
        self.assertEqual(final.observe(values,.4,9)[1].reason,'limited')
        self.assertEqual(final.observe(values,.4,9,list(range(1,10)))[1].reason,'central')
        self.assertEqual(final.observe([5]*24,.4,9,ORDER)[1].reason,'hold')

    def test_bad_input_and_legacy(self):
        for order in ([1]*9,list(range(9)),[True]+list(range(2,10)),[1],ORDER+[2]):
            with self.assertRaises(ValueError):
                final.individual([2]*24,9,.4,order)
        for values in ([3]*25,[True]*24,[0,100]*12,[math.inf]*24):
            with self.assertRaises(ValueError):
                final.individual(values,9,.4)
        with self.assertRaises(ValueError):
            final.individual([3]*24,101,.4,ORDER)
        values = json.loads(EXAMPLE.read_text())
        self.assertEqual(final.observe(values,.4,101),previous.observe(values,.4,101))

    def test_late_adjustment_and_unmet_last_stop(self):
        for low,n in ((4,36),(2,48),(1,48)):
            data = [10,10.4,10.8,11.2]*12
            random.Random(7).shuffle(data)
            data[0] = low
            x,a = final.observe(data,.2,9)
            self.assertEqual(x.boards,n)
            if low==1:
                self.assertFalse(x.threshold_met)
                self.assertEqual((x,a),first.observe(data,.2,9))
            else:
                self.assertEqual(a.reason,'late')
                trim = statistics.mean(sorted(data[:n])[n//6:-n//6])
                self.assertAlmostEqual(a.shift,.375*(x.mean-trim))

    def test_cap_is_relative_to_fallback(self):
        values = [4,4.25,4.5,4.75]*6
        x = relative.observe(values,.4)
        ticks = list(map(relative.ticks,values))
        for sign in (-1,1):
            a = rank.Decision('scheduled',sign*.25,.88,.01,1.)
            b = final.refine(ticks,x,9,tail.history(),a)
            self.assertEqual(b.reason,'capped')
            self.assertAlmostEqual(b.shift,.01+sign*2*x.se)
            self.assertLess(b.weight,1.)

    def test_prediction_matches_replay(self):
        panel = boot.load_scores('XMC2016')['no_first']
        flat = [v for row in panel for v in row]
        rng = random.Random(123)
        for indexes,slot in study.assignments(len(panel),123,50):
            rng.sample(range(len(panel)),48)
            order = rng.sample(range(1,10),9)
            values = [flat[i] for i in indexes]
            ticks = list(map(relative.ticks,values))
            x,_,(_,pair) = study.estimate(ticks,9,.3,tail.history(),rank.excess(),slot)
            for a,o in zip(pair,(order,None)):
                self.assertEqual(final.observe(values,.3,9,o),(x,a))
                self.assertTrue(min(values[:x.boards])<=x.mean-a.shift<=max(values[:x.boards]))


class JointResults(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        study.verify()
        cls.tables = {name:joint.read(name) for name in study.SAMPLES}

    def test_fixed_keys_and_trials(self):
        baseline,groups = study.baseline()
        self.assertEqual([len(self.tables[k]) for k in study.SAMPLES],[372,372,224,168,160,372,100])
        self.assertEqual(sum(r['trials'] for v in self.tables.values() for r in v),24680000)
        for sample,rows in self.tables.items():
            for r in rows:
                study.validate(r,baseline)
                if r['reference']==101:
                    self.assertEqual(r['joint_rmse_pp'],r['balanced_rmse_pp'])
                    self.assertEqual(r['scores_exceed_pct'],r['balanced_exceed_pct'])
                if r['family']=='original':
                    self.assertLessEqual(r['max_translation_error_pp'],1e-12)
            if sample in ('main','repeat','confirm'):
                self.assertEqual({study.key(r):r['group'] for r in rows},groups)
                if sample!='main':
                    seed = 20261222 if sample=='repeat' else 20261224
                    for r in rows:
                        self.assertEqual(r['seed'],seed)
                        self.assertEqual(r['trials'],50000 if r['group'] in study.FOCUS else 10000)

    def test_attribution_reconciles(self):
        groups = defaultdict(list)
        table = list(study.focus_table(self.tables,joint.read('causes')))
        self.assertEqual(len(table),29)
        self.assertEqual(table,joint.read('focus29'))
        for r in joint.read('causes'):
            groups[r['panel'],9,r['scenario'],r['target_rmse_pp']].append(r)
        rows = joint.saved('focus29')
        self.assertEqual(set(groups),{study.key(r) for r in rows})
        for r in rows:
            parts = groups[study.key(r)]
            self.assertEqual(sum(g['count'] for g in parts),r['trials'])
            self.assertAlmostEqual(sum(g['loss_vs_midpoint_pp2'] for g in parts),
                                   r['balanced_rmse_pp']**2-r['midpoint_rmse_pp']**2,12)
            self.assertAlmostEqual(sum(g['gain_vs_balanced_pp2'] for g in parts),r['balanced_gain_pp2'],12)
            net = sum(g['old_created_low']+g['old_created_high']-g['old_saved'] for g in parts)
            self.assertAlmostEqual(100*net/r['trials'],r['balanced_exceed_pct']-r['midpoint_exceed_pct'])
            for key in ('saved','created'):
                self.assertEqual(sum(g['joint_'+key] for g in parts),r['balanced_'+key])

    def test_paired_mcse_and_zero_floor(self):
        diffs = boot.PairedLoss()
        numbers = [.5,-.25,0.,.125]
        for v in numbers:
            diffs.add(v)
        p = study.paired(diffs,2,1,4)
        self.assertAlmostEqual(p['mcse_pp2'],statistics.stdev(numbers)/2)
        self.assertAlmostEqual(p['mcse_pp'],100*statistics.stdev([1,1,-1,0])/2)
        self.assertEqual(p['gain_pp'],25.)
        row = dict(joint_rmse_pp=.11,midpoint_rmse_pp=.12,joint_exceed_pct=0,midpoint_exceed_pct=0)
        self.assertEqual(study.outcomes(row),('win','tie','one_win'))
        row['joint_exceed_pct'] = .01
        self.assertEqual(study.outcomes(row)[-1],'mixed')

    def test_summary_and_audit(self):
        self.assertEqual(list(study.summaries(self.tables)),joint.read('summary'))
        for r in joint.read('summary'):
            self.assertEqual(sum(r[k] for k in ('both_win','one_win','mixed','tie','one_loss','both_loss')),
                             r['conditions'])
        for file,sample in (('audit','new'),('holdout_audit','holdout')):
            valid = set()
            for r in joint.read(file):
                ok = r['min_pct']>=0 and r['max_pct']<=200/3
                self.assertEqual(ok,r['status']=='included')
                if ok:
                    valid.add((r['panel'],r['scenario']))
            self.assertEqual(valid,{(r['panel'],r['scenario']) for r in self.tables[sample]})

    def test_cli(self):
        def run(*args):
            return subprocess.run([sys.executable,'-BS',str(ROOT/'src/joint.py'),*args],
                                  input=EXAMPLE.read_text(),capture_output=True,text=True)
        result = run('--scores','-','--reference','9','--order',*map(str,ORDER),'--format','json')
        self.assertEqual(result.returncode,0,result.stderr)
        self.assertEqual(json.loads(result.stdout)[0]['reason'],'scheduled')
        result = run('--view','focus29','--sample','confirm','--format','csv')
        self.assertEqual(len(result.stdout.splitlines()),30)
        self.assertNotEqual(run('--view','focus29','--sample','new').returncode,0)
        self.assertNotEqual(run('--reference','9').returncode,0)


if __name__=='__main__':
    unittest.main()
