"""Check refinement at the stop, the frozen loss set and event-level reconciliation."""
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
import boot
import refine as cli
import refine_adjustment as rule
import refine_followup as extra
import refine_study as study
import relative
from guard_study import panels

ORDER = list(range(1,10))
EXAMPLE = ROOT/'examples/refine_scores.json'


class Rule(unittest.TestCase):
    def test_margin_stop_and_translation(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        def stream():
            yield from values
            self.fail('Read past stop')
        result = rule.observe(stream(),.4,9,ORDER)
        x,c,d,selected,why,shift,reason = result
        self.assertEqual((x.boards,reason),(24,'spread'))
        gap = x.mean-statistics.mean(sorted(map(float,values))[4:-4])
        self.assertAlmostEqual(shift,selected.shift+.08*(gap-x.se/8),14)
        stricter = rule.observe(values,.3,9,ORDER)
        self.assertEqual(stricter[:5],result[:5])
        self.assertEqual(stricter[5:],(selected.shift,'near'))
        moved = rule.observe([v+2 for v in values]+[55]*24,.4,9,ORDER)
        self.assertEqual(moved[1:],result[1:])
        self.assertAlmostEqual(moved[0].mean-x.mean,2)
        self.assertEqual(rule.finish(x,selected,(999.,'rounds'),.4),(selected.shift,'range'))

    def test_fallback(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        for ref in (9,101):
            self.assertEqual(rule.individual(values,ref,.4),rule.prior.individual(values,ref,.4))
        for ref,order in ((101,ORDER),(9,[1]*9),(9,list(range(9)))):
            with self.assertRaises(ValueError):
                rule.individual(values,ref,.4,order)
        for low,n in ((4,36),(2,48)):
            data = [10,10.4,10.8,11.2]*12
            random.Random(7).shuffle(data)
            data[0] = low
            x,_,_,selected,_,shift,reason = rule.observe(data,.2,9,ORDER)
            self.assertEqual((x.boards,reason,shift),(n,'unchanged',selected.shift))
        self.assertEqual(rule.individual([4]*24,9,.4,ORDER)['reason'],'unchanged')

    def test_preassigned_rank_and_peak_shape(self):
        for slot in range(9):
            grouped = [int(slot in triple) for triple in boot.BLOCK]*2
            self.assertEqual(sum(grouped),8)
            self.assertEqual(rule.contrast(grouped,slot),1.)
            self.assertEqual(rule.contrast([-v for v in grouped],slot),0.)
            self.assertEqual(rule.contrast([7]*24,slot),.5)
        values = [9]*9+[10]*15
        x,_,_,sel,_,shift,why = rule.observe(values,.4,9,ORDER)
        self.assertEqual(why,'dense')
        self.assertAlmostEqual(x.mean-shift,.8*(x.mean-sel.shift)+.2*9.5)

    def test_study_matches_cli(self):
        p6 = next(p for k,p,y,ref in panels(study.verify()) if k==study.P6)
        xmc = boot.load_scores('XMC2016')['no_first']
        seen = Counter()
        for panel,seed,factor in ((p6,1000,2),(xmc,655,2),(xmc,675,1.75)):
            flat = [z*factor for row in panel for z in row]
            rng = random.Random(seed)
            for idx,slot in study.paired.assignments(len(panel),seed,250):
                rng.sample(range(len(panel)),48)
                order = rng.sample(range(1,10),9)
                values = [flat[i] for i in idx]
                path = list(map(relative.ticks,values))
                x,a,c,d,selected,why,offer = study.predict(path,9,.4,slot)
                shift,reason = rule.finish(x,selected,offer,.4)
                self.assertEqual((x,c,d,selected,why,shift,reason),rule.observe(values,.4,9,order))
                self.assertTrue(rule.early.in_range(x,shift))
                if c.shift==d.shift or x.boards!=24:
                    self.assertEqual(shift,selected.shift)
                if reason=='rounds':
                    self.assertGreaterEqual(rule.contrast(path[:24],slot),.85)
                    self.assertAlmostEqual(shift,selected.shift-x.se/4)
                seen[reason] += 1
        self.assertTrue({'spread','trim','rounds','unchanged'}<=set(seen))

    def test_paired_batch_reuse(self):
        rows = [dict(panel='XMC2016',reference=9,scenario='original',family='original',
                     sample='fresh',seed=512,trials=400,target_rmse_pp=t)
                for t in (.5,.4,.3,.2)]
        panel = [[v*2 for v in row] for row in boot.load_scores('XMC2016')['no_first']]
        truth = study.correction.nine_mean(panel)
        together = study.evaluate((rows,panel,truth))
        self.assertEqual(together,[study.evaluate(([r],panel,truth))[0] for r in rows])
        flat = [relative.ticks(v) for block in panel for v in block]
        row,_,blocks = together[1]
        gains,changes = [],[]
        for indices,slot in study.paired.assignments(len(panel),512,row['trials']):
            x,_,_,_,sel,_,offer = study.predict([flat[i] for i in indices],9,.4,slot)
            shift,_ = rule.finish(x,sel,offer,.4)
            e,f = x.mean-truth-sel.shift,x.mean-truth-shift
            gains.append(e*e-f*f)
            changes.append(100*((abs(e)>.4)-(abs(f)>.4)))
        for label,data in (('pp2',gains),('pp',changes)):
            self.assertAlmostEqual(row['selector_gain_'+label],statistics.mean(data),13)
            self.assertAlmostEqual(row['selector_mcse_'+label],statistics.stdev(data)/math.sqrt(len(data)),13)
        self.assertEqual(len(blocks),20)
        for j,block in enumerate(blocks):
            self.assertAlmostEqual(sum(changes[j*20:(j+1)*20]),100*(block[5]-block[7]))


class Study(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records,cls.flags = study.baseline()
        cls.tables = {s:cli.read(s) for s in (*study.SAMPLES,'causes','blocks')}

    def test_frozen_plan_and_scores(self):
        jobs = list(study.jobs(study.verify(),self.flags))
        self.assertEqual(len(jobs),2300)
        self.assertEqual(sum(m['trials'] for m,_,_ in jobs),94520000)
        self.assertEqual(len(self.records),1512)
        expected = {(m['sample'],study.key(m)):m for m,_,_ in jobs}
        for sample in study.SAMPLES:
            for row in self.tables[sample]:
                meta = expected.pop((sample,study.key(row)))
                self.assertEqual(meta,{k:row[k] for k in meta})
                study.validate(row,self.records)
                for method in study.TRACKED[:-1]:
                    net = row[method+'_saved']-row[method+'_created']
                    self.assertAlmostEqual(row[method+'_gain_pp'],100*net/row['trials'],12)
                    self.assertGreaterEqual(row[method+'_mcse_pp2'],0)
                if row['reference']==101:
                    self.assertEqual(row['n_unchanged'],row['trials'])
        self.assertFalse(expected)
        for s,seed,n,trials in (('fresh',20270113,372,20000),('skew',20270114,156,20000),
                                ('rfcheck',20270115,208,100000),('p6check',20270116,52,100000)):
            self.assertEqual(len(self.tables[s]),n)
            for r in self.tables[s]:
                self.assertEqual(r['seed'],seed)
                self.assertEqual(r['trials'],500000 if s=='p6check' and r['scenario']=='sd_2' else trials)

    def test_focus_and_m2_accounting(self):
        cases = cli.saved('focus','main')
        self.assertEqual(len(cases),21)
        self.assertEqual(sum(r['rmse18'] for r in cases),18)
        self.assertEqual(sum(r['rate5'] for r in cases),5)
        fixed = {study.key(r) for r in cases}
        for sample in study.MAIN:
            self.assertEqual(fixed,{study.key(r) for r in self.tables[sample] if r['rmse18'] or r['rate5']})
        audit = cli.saved('focus','rfaudit')
        self.assertEqual(len(audit),52)
        self.assertEqual(sum(r['created_low']+r['created_high'] for r in audit),39)
        self.assertEqual(sum(r['saved'] for r in audit),29)
        for scenario,net in (('sd_1.5',14),('sd_2',11)):
            self.assertEqual(sum(r['before_net'] for r in audit if r['scenario']==scenario),net)
        for row in cases+audit:
            ref = self.records[row['sample'],study.key(row)]
            m = row['against']
            self.assertEqual(ref[m+'_created']-ref[m+'_saved'],row['before_net'])
            self.assertAlmostEqual(row['before_mse_pp2'],-ref[m+'_gain_pp2'],12)
            self.assertEqual(row['after_net'],row['before_net']+row['new']-row['removed'])

    def test_protected_sets_and_new_losses(self):
        groups = dict(study.subsets('main',self.tables['main']))
        for name,n,cap in (('changed',340,3),('focus29',29,0),('union29',29,0),('stress',156,4)):
            rows = self.tables['stress'] if name=='stress' else groups[name]
            s = study.paired.summary('test',name,rows,'refine','midpoint')
            self.assertEqual(s['rmse_wins'],n)
            self.assertLessEqual(s['exceed_losses'],cap)
        for name,against,r,e in (('changed','transfer',17,4),('changed','early',5,5),('rf','transfer',5,0)):
            s = study.paired.summary('test',name,groups[name],'refine',against)
            self.assertLessEqual(s['rmse_losses'],r)
            self.assertLessEqual(s['exceed_losses'],e)
        for g in ('changed','rf','without-xmc','p6'):
            summary = study.paired.summary('main',g,groups[g],'refine','selector')
            self.assertLess(summary['rmse_pp'],summary['reference_rmse_pp'])
            self.assertLess(summary['exceed_pct'],summary['reference_exceed_pct'])
        for i,metric in enumerate(('rmse','exceed')):
            freq = Counter(study.transition(r)[metric+'_change'] for r in groups['changed'])
            for method,labels in [('selector',('retained','resolved')),('refine',('retained','new'))]:
                n = sum(study.paired.outcomes(r,method,'transfer')[i]=='loss' for r in groups['changed'])
                self.assertEqual(n,sum(freq[l] for l in labels))

    def test_reports_and_block_uncertainty(self):
        for name,rows in study.reports(self.tables).items():
            self.assertEqual(study.t.csv_bytes(rows),(study.OUT/(name+'.csv')).read_bytes())
        self.assertEqual(len(self.tables['blocks']),35440)
        for s in ('rfaudit','rfcheck'):
            for method in ('selector','refine'):
                sums = Counter()
                for b in self.tables['blocks']:
                    if b['sample']==s and b['panel']==study.M2:
                        sums[b['block']] += b[method+'_count']-b['damping_count']
                entry, = [r for r in cli.saved('uncertainty',s,against='damping')
                          if r['subset']=='m2_a' and r['method']==method]
                self.assertEqual(entry['net_events'],sum(sums.values()))
                self.assertAlmostEqual(entry['mcse_events'],statistics.stdev(sums.values())*math.sqrt(20),10)

    def test_followup(self):
        groups = {}
        for r in cli.read('followup'):
            groups.setdefault(study.key(r),[]).append(r)
        self.assertEqual(len(groups),18)
        expected = {study.key(r) for r in cli.saved('losses','fresh') if r['family']!='original'}
        expected.update(study.key(r) for r in cli.saved('m2-high','rfcheck'))
        self.assertEqual(set(groups),expected)
        self.assertEqual([extra.combine(groups[k]) for k in sorted(groups)],cli.saved('pooled'))
        for r in cli.saved('pooled'):
            self.assertEqual(r['trials'],1000000)
            for m in study.TRACKED[:-1]:
                self.assertAlmostEqual(r[m+'_net_events']/10000,
                                       r['refine_exceed_pct']-r[m+'_exceed_pct'],12)
                self.assertGreaterEqual(r[m+'_mcse_pp2'],0)

    def test_cli(self):
        def invoke(*args):
            return subprocess.run([sys.executable,'-BS',str(ROOT/'src/refine.py'),*args],
                                  capture_output=True,text=True)
        raw = invoke('--scores',str(EXAMPLE),'--reference','9','--order',*map(str,ORDER),'--format','json')
        r, = json.loads(raw.stdout)
        self.assertEqual((r['boards'],r['reason']),(24,'spread'))
        self.assertNotEqual(r['shift_pp'],r['selector_shift_pp'])
        for view,n in (('union21',21),('m2-high',8),('rmse18',18),('rate5',5)):
            rows = json.loads(invoke('--view',view,'--format','json').stdout)
            self.assertEqual(len(rows),n)
            self.assertTrue(all(r['against']==('damping' if view=='m2-high' else 'transfer') for r in rows))
        self.assertTrue(invoke('--view','new-loss','--format','csv').stdout.startswith('panel,'))
        for args in (('--view','new-loss','--against','selector'),('--scores',str(EXAMPLE)),
                     ('--view','uncertainty','--sample','main'),('--view','rmse18','--sample','stress')):
            self.assertEqual(invoke(*args).returncode,2)


if __name__=='__main__':
    unittest.main()
