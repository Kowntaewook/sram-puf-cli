"""Frozen comparisons, paired arithmetic and CLI parity for transfer."""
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
import evidence_adjustment as previous
import relative
import transfer as cli
import transfer_adjustment as rule
import transfer_study as study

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

    def test_boundaries(self):
        path = list(map(relative.ticks,[5]*12+[6]*11+[7]))
        x = relative.observe_ticks(path,.4)
        width = rule.tail.history().width
        def revise(a,b):
            return rule.revise(path,x,9,0,a,b,width)
        for ratio in (1/16,1/8):
            a = rule.rank.Decision('shape',x.se*ratio)
            b = rule.rank.Decision('discordant',2*a.shift/3)
            self.assertEqual(revise(a,b).reason,'discordant' if ratio<1/8 else 'spread')
        for r in (125.5/128,126/128):
            a = rule.rank.Decision('bound',-.2,r,0.,.7)
            b = rule.rank.Decision('constrained',-.1,r,0.,.35)
            self.assertEqual(revise(a,b).reason,'constrained' if r<126/128 else 'release')
        too_far = rule.rank.Decision('shape',x.lower_gap)
        self.assertEqual(revise(too_far,too_far),too_far)

    def test_rule_matches_study(self):
        panel = boot.load_scores('XMC2016')['no_first']
        flat = [v for row in panel for v in row]
        reasons = set()
        for factor in (1,.5):
            rng = random.Random(675)
            for idx,slot in study.paired.assignments(len(panel),675,500):
                rng.sample(range(len(panel)),48)
                order = rng.sample(range(1,10),9)
                values = [flat[i]*factor for i in idx]
                path = list(map(relative.ticks,values))
                x,a,b,c = study.predict(path,9,.4,slot)
                self.assertEqual((x,c),rule.observe(values,.4,9,order))
                self.assertEqual((x,b),previous.observe(values,.4,9,order))
                moved = study.predict([v+2*relative.SCALE for v in path],9,.4,slot)
                self.assertEqual(moved[1:],(a,b,c))
                self.assertTrue(rule.early.in_range(x,c.shift))
                reasons.add(c.reason)
                if c.reason=='release':
                    self.assertEqual(c.shift,a.shift)
                    self.assertGreaterEqual(a.strength,126/128)
                if c.reason=='taper':
                    self.assertTrue(b.shift<c.shift<=a.shift+1e-15)
                if c.reason=='spread':
                    self.assertLessEqual(abs(c.shift),1.5*abs(a.shift))
        self.assertTrue({'taper','spread','release','discordant'}<=reasons)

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
            x,_,b,c = study.predict([flat[i] for i in indices],9,.4,slot)
            e,f = x.mean-y-b.shift,x.mean-y-c.shift
            gains.append(e*e-f*f)
            changes.append(100*((abs(e)>.4)-(abs(f)>.4)))
        for label,data in (('pp2',gains),('pp',changes)):
            self.assertAlmostEqual(row['evidence_gain_'+label],statistics.mean(data),13)
            self.assertAlmostEqual(row['evidence_mcse_'+label],statistics.stdev(data)/math.sqrt(len(data)),13)


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lock = study.verify()
        cls.records,cls.flags = study.baseline()
        cls.data = {s:cli.read(s) for s in (*study.SAMPLES,'causes')}

    def test_locked_plan_and_same_draws(self):
        audit = []
        jobs = list(study.jobs(self.lock,self.flags,audit))
        self.assertEqual(cli.read('audit'),audit)
        planned = [m for m,_,_ in jobs if m['sample']!='p6']
        self.assertEqual(len(planned),3932)
        self.assertEqual(sum(m['trials'] for m in planned),74320000)
        self.assertEqual(len(jobs),3984)
        self.assertEqual(sum(m['trials'] for m,_,_ in jobs),81120000)
        for r in self.data['p6']:
            self.assertEqual((r['panel'],r['seed']),('SRAM_1024x32_m16',20270104))
            self.assertEqual(r['trials'],500000 if r['scenario']=='sd_2' else 100000)
        self.assertEqual(cli.saved('without-xmc','p6'),cli.saved('all','p6'))
        expected = {(m['sample'],study.key(m)):m for m,_,_ in jobs}
        self.assertEqual(len(expected),len(jobs))
        for sample in study.SAMPLES:
            for row in self.data[sample]:
                meta = expected.pop((sample,study.key(row)))
                self.assertEqual(meta,{k:row[k] for k in meta})
                study.validate(row,self.records)
                for col in ('_rmse_pp','_exceed_pct'):
                    f = (lambda v:v*v) if col=='_rmse_pp' else (lambda v:v)
                    # Body and rounds change disjoint sets of draws.
                    self.assertAlmostEqual(f(row['body'+col])+f(row['rounds'+col]),
                                           f(row['transfer'+col])+f(row['evidence'+col]),11)
                if row['reference']==101:
                    self.assertEqual(row['transfer_rmse_pp'],row['evidence_rmse_pp'])
                    self.assertEqual(row['transfer_exceed_pct'],row['evidence_exceed_pct'])
        self.assertFalse(expected)

    def test_causes_reconcile(self):
        groups = defaultdict(list)
        for part in self.data['causes']:
            groups[study.key(part)].append(part)
        self.assertEqual(len(groups),194)
        for row in cli.saved('regressed194'):
            g = groups.pop(study.key(row))
            self.assertEqual(len(g),4)
            self.assertEqual(sum(p['count'] for p in g),row['trials'])
            self.assertEqual(sum(p['net_saved'] for p in g),row['evidence_saved']-row['evidence_created'])
            self.assertAlmostEqual(math.fsum(p['recovered_pp2'] for p in g),row['evidence_gain_pp2'],13)
            self.assertAlmostEqual(math.fsum(p['loss_vs_early_pp2'] for p in g),
                                   row['evidence_rmse_pp']**2-row['early_rmse_pp']**2,12)
            self.assertAlmostEqual(100*sum(p['extra_exceedances'] for p in g)/row['trials'],
                                   row['evidence_exceed_pct']-row['early_exceed_pct'],12)
        self.assertEqual(Counter(r['leading'] for r in cli.read('focus')),
                         dict(discordant=165,constrained=6,separated=23))

    def test_fixed_sets_and_averages(self):
        for sample in study.MAIN:
            rows = dict(study.subsets(sample,self.data[sample]))
            for name,n in (('original',32),('changed',340),('regressed194',194),('rate34',34),
                           ('main7',7),('focus29',29),('without-xmc',292)):
                self.assertEqual(len(rows[name]),n)
            self.assertTrue(all(r['panel']!='XMC2016' for r in rows['without-xmc']))
        for sample in study.STRESS:
            rows = dict(study.subsets(sample,self.data[sample]))
            for name,n in (('stress8',8),('stress10',10),('without-xmc',140)):
                self.assertEqual(len(rows[name]),n)
        for name,rows in study.reports(self.data).items():
            self.assertEqual(study.t.csv_bytes(rows),(study.OUT/(name+'.csv')).read_bytes())
        blocks = defaultdict(list)
        for r in cli.saved('without-xmc'):
            blocks[r['panel'].split('_')[0]].append(r['transfer_rmse_pp'])
        self.assertEqual(set(blocks),{'RF','SRAM','STM32'})
        group = next(r for r in cli.read('weights') if r['sample']=='main' and
                     r['subset']=='without-xmc' and r['weighting']=='group')
        self.assertAlmostEqual(group['transfer_rmse_pp'],
                               statistics.mean(statistics.mean(g) for g in blocks.values()),14)

    def test_protected_comparisons(self):
        summary = {(r['sample'],r['subset'],r['against']):r for r in cli.read('summary')
                   if r['method']=='transfer'}
        for sample,group,n,max_loss in (('main','changed',340,3),('main','focus29',29,0),
                                        ('stress','all',156,4)):
            result = summary[sample,group,'midpoint']
            self.assertEqual(result['rmse_wins'],n)
            self.assertLessEqual(result['exceed_losses'],max_loss)
        for sample in ('main','stress','replay','asymmetry'):
            for against in ('evidence','early'):
                row = summary[sample,'without-xmc',against]
                self.assertLess(row['rmse_pp'],row['reference_rmse_pp'])
                self.assertLess(row['exceed_pct'],row['reference_exceed_pct'])

    def test_cli_and_invalid_combinations(self):
        cmd = [sys.executable,'-BS',str(ROOT/'src/transfer.py')]
        out = subprocess.check_output(cmd+['--view','new-loss','--format','json'])
        new = json.loads(out)
        self.assertEqual(new,cli.saved('new-loss'))
        self.assertTrue(all('new' in (r['rmse_change'],r['exceed_change']) for r in new))
        for flags in (['--view','regressed194','--sample','stress'],
                      ['--view','causes','--sample','replay'],['--view','weights','--target-rmse','.4']):
            self.assertEqual(subprocess.run(cmd+flags,capture_output=True).returncode,2)


if __name__=='__main__':
    unittest.main()
