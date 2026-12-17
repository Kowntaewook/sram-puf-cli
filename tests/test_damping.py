"""Frozen comparisons, paired arithmetic and CLI parity for damping."""
from collections import Counter, defaultdict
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
import boot
import transfer_adjustment as previous
import relative
import damping as cli
import damping_adjustment as rule
import damping_study as study

ORDER = [3,4,5,7,2,6,8,1,9]
EXAMPLE = ROOT/'examples/joint_scores.json'


class Rule(unittest.TestCase):
    def test_prefix_translation_and_fallback(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        def stream():
            yield from values
            self.fail('Read past the stop')
        x,a = rule.observe(stream(),.4,9,ORDER)
        y,b = rule.observe([z+2 for z in values]+[55]*24,.4,9,ORDER)
        self.assertEqual((x.boards,y.boards,a.reason),(24,24,'release'))
        self.assertEqual(a,b)
        self.assertAlmostEqual(y.mean-x.mean,2)
        self.assertEqual(rule.observe([5]*24,.4,9,ORDER),previous.observe([5]*24,.4,9,ORDER))
        for ref in (9,101):
            self.assertEqual(rule.individual(values,ref,.4),previous.individual(values,ref,.4))
        for ref,order in ((101,ORDER),(9,[1]*9),(9,list(range(9)))):
            with self.assertRaises(ValueError):
                rule.individual(values,ref,.4,order)
        for low,n in ((4,36),(2,48)):
            data = [10,10.4,10.8,11.2]*12
            random.Random(7).shuffle(data)
            data[0] = low
            x,c = rule.observe(data,.2,9,ORDER)
            self.assertEqual(x.boards,n)
            self.assertEqual((x,c),previous.observe(data,.2,9,ORDER))

    def test_two_clusters_and_protected_shifts(self):
        values = [9]*9+[10]*15
        order = list(range(1,10))
        x,d = rule.observe(values,.4,9,order)
        self.assertEqual(d.reason,'peaks')
        self.assertAlmostEqual(x.mean-d.shift,.45*x.mean+.55*9.5)
        for reason in ('bound','supported','outside','upper'):
            prev = rule.rank.Decision(reason,-.2,.95,0.,.7)
            self.assertEqual(rule.revise([],x,9,0,prev,prev,.5),(prev,prev.shift,prev.shift))
        with self.assertRaises(ValueError):
            rule.revise([],x,9,0,d,d,.5)

    def test_replay_and_cli_match(self):
        p6 = next(p for k,p,y,ref in study.guard_study.panels(study.verify()) if k==study.P6)
        xmc = boot.load_scores('XMC2016')['no_first']
        reasons = set()
        for panel,seed,factor in ((p6,1000,2),(xmc,675,1),(xmc,675,.7)):
            flat = [z*factor for row in panel for z in row]
            rng = random.Random(seed)
            for idx,slot in study.paired.assignments(len(panel),seed,300):
                rng.sample(range(len(panel)),48)
                order = rng.sample(range(1,10),9)
                values = [flat[i] for i in idx]
                path = list(map(relative.ticks,values))
                x,a,b,c,d,center,scale = study.predict(path,9,.4,slot)
                self.assertEqual((x,d),rule.observe(values,.4,9,order))
                self.assertEqual((x,c),previous.observe(values,.4,9,order))
                moved = study.predict([v+2*relative.SCALE for v in path],9,.4,slot)
                self.assertEqual(moved[1:],(a,b,c,d,center,scale))
                for shift in (center,scale,d.shift):
                    self.assertTrue(rule.early.in_range(x,shift))
                if a.reason in (*rule.evidence.ACTIVE,'upper','outside') or x.boards>24:
                    self.assertEqual((c,c.shift,c.shift),(d,center,scale))
                reasons.add(d.reason)
        self.assertTrue({'damp','wide','recenter','release','taper'}<=reasons)

    def test_scale_shrinkage(self):
        # Both central locations coincide, so full attenuation halves the shift.
        values = [8]+[9.5]*10+[10]*2+[10.5]*10+[12]
        path = list(map(relative.ticks,values))
        x = relative.observe_ticks(path,.4)
        a = rule.rank.Decision('shape',.1,None,.1)
        b,center,scale = rule.revise(path,x,9,0,a,a,.55)
        self.assertEqual(b.reason,'damp')
        self.assertEqual(center,.1)
        self.assertAlmostEqual(b.shift,.05)
        self.assertAlmostEqual(scale,b.shift)

    def test_paired_statistics_and_target_reuse(self):
        rows = [dict(panel='XMC2016',reference=9,scenario='original',family='original',
                     sample='test',seed=512,trials=200+i*10,target_rmse_pp=t)
                for i,t in enumerate((.5,.4,.3,.2))]
        panel = boot.load_scores('XMC2016')['no_first']
        y = study.correction.nine_mean(panel)
        together = study.evaluate((rows,panel,y))
        self.assertEqual(together,[study.evaluate(([r],panel,y))[0] for r in rows])
        flat = [relative.ticks(v) for block in panel for v in block]
        row = together[1][0]
        gains,changes = [],[]
        for indices,slot in study.paired.assignments(len(panel),512,row['trials']):
            x,_,_,b,c,_,_ = study.predict([flat[i] for i in indices],9,.4,slot)
            e,f = x.mean-y-b.shift,x.mean-y-c.shift
            gains.append(e*e-f*f)
            changes.append(100*((abs(e)>.4)-(abs(f)>.4)))
        for label,data in (('pp2',gains),('pp',changes)):
            self.assertAlmostEqual(row['transfer_gain_'+label],statistics.mean(data),13)
            self.assertAlmostEqual(row['transfer_mcse_'+label],statistics.stdev(data)/math.sqrt(len(data)),13)


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records,cls.flags = study.baseline()
        cls.data = {s:cli.read(s) for s in (*study.SAMPLES,'causes')}

    def test_replay_and_plan(self):
        audit = []
        jobs = list(study.jobs(study.verify(),self.flags,audit))
        self.assertEqual(cli.read('audit'),audit)
        self.assertEqual(len(jobs),4708)
        self.assertEqual(sum(m['trials'] for m,_,_ in jobs),101920000)
        self.assertEqual(len(self.records),3984)
        self.assertEqual(len(self.data['peaks']),144)
        self.assertEqual(sum(r['status']=='included' for r in audit),36)
        expected = {(m['sample'],study.key(m)):m for m,_,_ in jobs}
        self.assertEqual(len(expected),len(jobs))
        for sample in study.SAMPLES:
            for row in self.data[sample]:
                meta = expected.pop((sample,study.key(row)))
                self.assertEqual(meta,{k:row[k] for k in meta})
                study.validate(row,self.records)
                for m in study.METHODS[:4]:
                    self.assertAlmostEqual(row[m+'_gain_pp'],
                                           100*(row[m+'_saved']-row[m+'_created'])/row['trials'],12)
                    self.assertGreaterEqual(row[m+'_mcse_pp2'],0)
                if sample=='p6check':
                    self.assertEqual((row['seed'],row['panel']),(20270107,study.P6))
                    self.assertEqual(row['trials'],1000000 if row['scenario']=='sd_2' else 100000)
                self.assertLessEqual(sum(row['n_'+a] for a in study.ACTIONS),row['n24'])
                self.assertLessEqual(row['n_smaller']+row['n_larger'],row['n24'])
                if row['reference']==101 or not row['n24']:
                    for col in ('_rmse_pp','_exceed_pct'):
                        self.assertEqual(row['transfer'+col],row['damping'+col])
        self.assertFalse(expected)

    def test_fixed_cohorts(self):
        base = {study.key(r):r for r in self.data['main'] if r['family']!='original'}
        rmse = {k for k,r in base.items() if r['transfer_rmse_pp']>r['early_rmse_pp']+1e-12}
        rate = {k for k,r in base.items() if r['transfer_exceed_pct']>r['early_exceed_pct']+1e-12}
        self.assertEqual((len(rmse),len(rate),len(rmse&rate)),(21,15,7))
        self.assertEqual(sum(base[k]['focus29'] for k in rmse|rate),6)
        for sample in study.MAIN:
            rows = dict(study.subsets(sample,self.data[sample]))
            for name,n in (('changed',340),('original',32),('without-xmc',292),
                           ('focus29',29),('regressed194',194),('p6',52)):
                self.assertEqual(len(rows[name]),n)
            for name,keys in (('rmse21',rmse),('rate15',rate),('union29',rmse|rate)):
                self.assertEqual({study.key(r) for r in rows[name]},keys)
        self.assertEqual({study.key(r) for r in cli.read('focus')},rmse|rate)

    def test_diagnosis_and_controls(self):
        details = defaultdict(list)
        for p in self.data['causes']:
            details[study.key(p)].append(p)
        for row in cli.saved('union29'):
            parts = details.pop(study.key(row))
            study.check_parts(row,parts)
            if row['rmse21']:
                self.assertEqual(max(parts,key=lambda p:p['loss_vs_early_pp2'])['reason'],'spread')
        self.assertFalse(details)
        rate = [r for r in cli.read('focus') if r['rate15']]
        self.assertEqual((sum(r['created_low'] for r in rate),sum(r['created_high'] for r in rate)),(664,55))
        controls = cli.read('controls')
        self.assertEqual(Counter(r['sample'] for r in controls),dict(main=29,p6=4))
        for row in controls:
            prior = self.records[row['sample'],study.key(row)]
            self.assertEqual(row['trials'],prior['trials'])
            for col in ('_rmse_pp','_exceed_pct'):
                self.assertAlmostEqual(row['transfer'+col],prior['transfer'+col],12)

    def test_protected_sets_and_reports(self):
        for name,rows in study.reports(self.data).items():
            self.assertEqual(study.t.csv_bytes(rows),(study.OUT/(name+'.csv')).read_bytes())
        summary = {(r['sample'],r['subset'],r['against']):r for r in cli.read('summary')}
        for sample,group,n,max_loss in (('main','changed',340,3),('main','focus29',29,0),
                                        ('stress','all',156,4)):
            result = summary[sample,group,'midpoint']
            self.assertEqual(result['rmse_wins'],n)
            self.assertLessEqual(result['exceed_losses'],max_loss)
        result = summary['main','changed','early']
        self.assertLess(result['rmse_losses'],21)
        self.assertLess(result['exceed_losses'],15)
        for sample,group in (('main','without-xmc'),('main','p6'),('p6','all')):
            row = summary[sample,group,'transfer']
            self.assertLess(row['rmse_pp'],row['reference_rmse_pp'])
            self.assertLess(row['exceed_pct'],row['reference_exceed_pct'])

    def test_cli(self):
        cmd = [sys.executable,'-BS',str(ROOT/'src/damping.py')]
        for sample,view in (('main','union29'),('trial','new-loss'),('p6check','sd2'),
                            ('peaks','variance'),('skew','stages'),('p6','controls')):
            out = subprocess.check_output(cmd+['--sample',sample,'--view',view,'--format','json'])
            self.assertEqual(json.loads(out),cli.saved(view,sample))
        for flags in (['--view','rate15','--sample','stress'],['--view','causes','--sample','trial'],
                      ['--view','sd2','--sample','peaks'],['--view','stages','--target-rmse','.4'],
                      ['--view','variance','--sample','main'],['--view','controls','--sample','trial']):
            self.assertEqual(subprocess.run(cmd+flags,capture_output=True).returncode,2)


if __name__=='__main__':
    unittest.main()
