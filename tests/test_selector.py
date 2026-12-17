"""Check the two-candidate contract, paired replay and frozen comparisons."""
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
import damping_adjustment as damping
import relative
import selector as cli
import selector_adjustment as rule
import selector_study as study

ORDER = list(range(1,10))
EXAMPLE = ROOT/'examples/selector_scores.json'


class Rule(unittest.TestCase):
    def test_stop_and_fallback(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        def stream():
            yield from values
            self.fail('Read past stop')
        x,c,d,result,why = rule.observe(stream(),.4,9,ORDER)
        self.assertEqual((x.boards,why),(24,'outward'))
        self.assertIs(result,c)
        self.assertNotEqual(d.shift,c.shift)
        moved = rule.observe([v+2 for v in values]+[55]*24,.4,9,ORDER)
        self.assertEqual(moved[1:],(c,d,result,why))
        self.assertAlmostEqual(moved[0].mean-x.mean,2)
        for ref in (9,101):
            self.assertEqual(rule.individual(values,ref,.4),damping.individual(values,ref,.4))
        for ref,order in ((101,ORDER),(9,[1]*9),(9,list(range(9)))):
            with self.assertRaises(ValueError):
                rule.individual(values,ref,.4,order)
        self.assertEqual(rule.individual([5]*24,9,.4,ORDER)['selected'],'same')
        for low,n in ((4,36),(2,48)):
            data = [10,10.4,10.8,11.2]*12
            random.Random(7).shuffle(data)
            data[0] = low
            x,c,d,result,why = rule.observe(data,.2,9,ORDER)
            self.assertEqual((x.boards,why),(n,'same'))
            self.assertEqual((x,result),damping.observe(data,.2,9,ORDER))
            self.assertEqual(result.shift,c.shift)

    def test_strict_cutoffs_and_final_reason(self):
        # Endpoints 8 and 12, central 20 span 2. Both strict inequalities tie.
        v = list(map(relative.ticks,[8]*2+[9]*10+[11]*10+[12]*2))
        x = relative.observe_ticks(v,.5)
        width = x.iqr/1.5
        c = damping.rank.Decision('spread',.1)
        d = damping.rank.Decision('wide',.05)
        self.assertEqual(rule.select(v,x,c,c,d,width),(d,'keep'))
        self.assertEqual(rule.select(v,x,c,c,d,width+.01),(c,'narrow'))
        v[0] -= 1
        x = relative.observe_ticks(v,.5)
        self.assertEqual(rule.select(v,x,c,c,d,width),(c,'outer'))
        a = damping.rank.Decision('shape',.1,.7)
        self.assertEqual(rule.select(v,x,a,c,d,width),(d,'keep'))
        for reason in ('damp','peaks','recenter'):
            d = damping.rank.Decision(reason,.05)
            self.assertEqual(rule.select(v,x,a,c,d,width),(d,'keep'))
        d = damping.rank.Decision('recenter',.15)
        self.assertEqual(rule.select(v,x,a,c,d,width),(c,'outward'))
        v[0] += 1
        x = relative.observe_ticks(v,.5)
        self.assertEqual(rule.select(v,x,a,c,d,width),(d,'keep'))

    def test_independent_cli_replay_and_all_paths(self):
        p6 = next(p for k,p,y,ref in study.old.guard_study.panels(study.verify()) if k==study.old.P6)
        xmc = boot.load_scores('XMC2016')['no_first']
        seen = set()
        for panel,seed,factor in ((p6,1000,2),(xmc,675,.7),(xmc,675,1.75)):
            flat = [z*factor for row in panel for z in row]
            rng = random.Random(seed)
            for idx,slot in study.paired.assignments(len(panel),seed,300):
                rng.sample(range(len(panel)),48)
                order = rng.sample(range(1,10),9)
                values = [flat[i] for i in idx]
                path = list(map(relative.ticks,values))
                x,a,c,d,chosen,why,_,_ = study.predict(path,9,.4,slot)
                self.assertEqual((x,c,d,chosen,why),rule.observe(values,.4,9,order))
                self.assertEqual((x,c),damping.previous.observe(values,.4,9,order))
                self.assertEqual((x,d),damping.observe(values,.4,9,order))
                self.assertIs(chosen,d if why in ('same','keep') else c)
                self.assertTrue(rule.early.in_range(x,chosen.shift))
                if a.reason in (*damping.evidence.ACTIVE,'outside','upper') or x.boards!=24:
                    self.assertEqual(why,'same')
                moved = study.predict([v+2*relative.SCALE for v in path],9,.4,slot)
                self.assertEqual(moved[1:6],(a,c,d,chosen,why))
                seen.add(why)
        self.assertEqual(seen,set(rule.LABELS))

    def test_paired_arithmetic_and_batching(self):
        rows = [dict(panel='XMC2016',reference=9,scenario='original',family='original',
                     sample='validation',seed=512,trials=400,target_rmse_pp=t)
                for t in (.5,.4,.3,.2)]
        panel = boot.load_scores('XMC2016')['no_first']
        truth = study.correction.nine_mean(panel)
        together = study.evaluate((rows,panel,truth))
        self.assertEqual(together,[study.evaluate(([r],panel,truth))[0] for r in rows])
        flat = [relative.ticks(v) for block in panel for v in block]
        row,_,blocks = together[1]
        gains,changes = [],[]
        for indices,slot in study.paired.assignments(len(panel),512,row['trials']):
            x,_,_,d,chosen,_,_,_ = study.predict([flat[i] for i in indices],9,.4,slot)
            e,f = x.mean-truth-d.shift,x.mean-truth-chosen.shift
            gains.append(e*e-f*f)
            changes.append(100*((abs(e)>.4)-(abs(f)>.4)))
        for label,data in (('pp2',gains),('pp',changes)):
            self.assertAlmostEqual(row['damping_gain_'+label],statistics.mean(data),13)
            self.assertAlmostEqual(row['damping_mcse_'+label],statistics.stdev(data)/math.sqrt(len(data)),13)
        self.assertEqual(len(blocks),20)
        for j,block in enumerate(blocks):
            self.assertAlmostEqual(sum(changes[j*20:(j+1)*20]),100*(block[3]-block[5]))


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records,cls.flags = study.baseline()
        cls.tables = {s:cli.read(s) for s in (*study.SAMPLES,'causes','blocks')}

    def test_plan_and_scores(self):
        jobs = list(study.jobs(study.verify(),self.flags))
        self.assertEqual(len(jobs),5496)
        self.assertEqual(sum(m['trials'] for m,_,_ in jobs),140080000)
        self.assertEqual(len(self.records),4708)
        expected = {(m['sample'],study.key(m)):m for m,_,_ in jobs}
        for sample in study.SAMPLES:
            for row in self.tables[sample]:
                meta = expected.pop((sample,study.key(row)))
                self.assertEqual(meta,{k:row[k] for k in meta})
                study.validate(row,self.records)
                self.assertLessEqual(row['trials']-row['n_same'],row['n24'])
                if row['reference']==101:
                    self.assertEqual(row['n_same'],row['trials'])
                for method in study.METHODS[:4]:
                    net = row[method+'_saved']-row[method+'_created']
                    self.assertAlmostEqual(row[method+'_gain_pp'],100*net/row['trials'],12)
                    self.assertGreaterEqual(row[method+'_mcse_pp2'],0)
        self.assertFalse(expected)
        for s,seed,n,trials in (('validation',20270109,372,20000),('skewcheck',20270110,156,20000),
                                ('rfaudit',20270112,208,100000),('p6audit',20270111,52,100000)):
            self.assertEqual(len(self.tables[s]),n)
            for r in self.tables[s]:
                self.assertEqual(r['seed'],seed)
                self.assertEqual(r['trials'],500000 if s=='p6audit' and r['scenario']=='sd_2' else trials)

    def test_frozen_focus_and_stage_accounting(self):
        focus = cli.read('focus')
        self.assertEqual(len(focus),116)
        self.assertEqual(sum(r['loss110'] for r in focus),110)
        self.assertEqual(sum(r['rate14'] for r in focus),14)
        rf97 = {study.key(r) for r in focus if r['rf97']}
        self.assertEqual(len(rf97),97)
        for s in ('main','validation','rfaudit'):
            self.assertEqual(rf97,{study.key(r) for r in self.tables[s] if r['rf97']})
        self.assertEqual(Counter(r['rmse_driver'] for r in focus if r['rf97']),{'center':96,'peaks':1})
        self.assertEqual(sum(r['scale_pp2']<0 for r in focus if r['rf97']),77)
        stages = ('transfer','center','scale','damping')
        for r in focus:
            prior = self.records['main',study.key(r)]
            for a,b,stage in zip(stages,stages[1:],('center','scale','peaks')):
                delta = prior[b+'_rmse_pp']**2-prior[a+'_rmse_pp']**2
                net = (prior[b+'_exceed_pct']-prior[a+'_exceed_pct'])*r['trials']/100
                self.assertAlmostEqual(r[stage+'_pp2'],delta,12)
                self.assertEqual(r[stage+'_net'],round(net))

    def test_protection_and_regressions(self):
        groups = dict(study.subsets('main',self.tables['main']))
        for name,n,cap in (('changed',340,3),('focus29',29,0),('union29',29,0),('stress',156,4)):
            rows = self.tables['stress'] if name=='stress' else groups[name]
            s = study.paired.summary('test',name,rows,'selector','midpoint')
            self.assertEqual(s['rmse_wins'],n)
            self.assertLessEqual(s['exceed_losses'],cap)
        early = study.paired.summary('test','changed',groups['changed'],'selector','early')
        self.assertLessEqual(early['rmse_losses'],5)
        self.assertLessEqual(early['exceed_losses'],6)
        for name in ('changed','rf','p6','without-xmc'):
            for against in (('transfer','damping') if name in ('changed','rf') else ('transfer',)):
                s = study.paired.summary('test',name,groups[name],'selector',against)
                self.assertLess(s['rmse_pp'],s['reference_rmse_pp'])
                self.assertLess(s['exceed_pct'],s['reference_exceed_pct'])
        for group in ('rf97','loss110','rf-rest','changed'):
            cases = groups[group]
            for i,metric in enumerate(('rmse','exceed')):
                freq = Counter(study.transition(r)[metric+'_change'] for r in cases)
                for method,labels in [('damping',('retained','resolved')),('selector',('retained','new'))]:
                    count = sum(study.paired.outcomes(r,method,'transfer')[i]=='loss' for r in cases)
                    self.assertEqual(count,sum(freq[l] for l in labels))

    def test_reports_and_block_uncertainty(self):
        for name,rows in study.reports(self.tables).items():
            self.assertEqual(study.t.csv_bytes(rows),(study.OUT/(name+'.csv')).read_bytes())
        # For a linear rate contrast, deletion SE equals the SE of block contrasts.
        blocks = defaultdict(int)
        for b in self.tables['blocks']:
            if b['sample']=='rfaudit':
                blocks[b['block']] += b['selector_count']-b['damping_count']
        rates = [100*v/(208*5000) for v in blocks.values()]
        entry, = [r for r in cli.read('uncertainty') if r['sample']=='rfaudit'
                  and r['subset']=='all' and r['against']=='damping']
        self.assertAlmostEqual(entry['exceed_delta_pp'],statistics.mean(rates),13)
        self.assertAlmostEqual(entry['exceed_mcse_pp'],statistics.stdev(rates)/math.sqrt(20),13)
        self.assertAlmostEqual(entry['rmse_delta_pp'],statistics.mean(
            r['selector_rmse_pp']-r['damping_rmse_pp'] for r in self.tables['rfaudit']),13)

    def test_cli(self):
        def invoke(*args):
            return subprocess.run([sys.executable,'-BS',str(ROOT/'src/selector.py'),*args],
                                  capture_output=True,text=True)
        raw = invoke('--scores',str(EXAMPLE),'--reference','9','--order',*map(str,ORDER),'--format','json')
        r, = json.loads(raw.stdout)
        self.assertEqual((r['selected'],r['selection']),('transfer','outward'))
        self.assertEqual(r['shift_pp'],r['transfer_shift_pp'])
        self.assertIn('방향',r['explanation'])
        self.assertEqual(len(json.loads(invoke('--view','rf97','--sample','rfaudit','--format','json').stdout)),97)
        self.assertTrue(invoke('--view','new-loss','--format','csv').stdout.startswith('panel,'))
        for args in (('--view','new-loss','--against','damping'),('--scores',str(EXAMPLE)),
                     ('--view','uncertainty','--sample','p6audit'),('--view','rf97','--sample','stress')):
            self.assertEqual(invoke(*args).returncode,2)


if __name__=='__main__':
    unittest.main()
