"""Shape rule boundaries, fixed cases, reproducibility and CLI checks."""
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path
from statistics import fmean
import subprocess
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import compact_study
import distributions
import relative
import shape as cli
import shape_adjustment as rule
import shape_study as study

EXAMPLE = ROOT/'examples/shape_scores.json'
ORDER = list(range(1,10))


class Policy(unittest.TestCase):
    def test_margin_is_target_specific(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        path = list(map(relative.ticks,values))
        x,_,_,_,sel,_,offer = compact_study.predict(path,9,.5,0,None)
        before = rule.route.choose(path,x,0,sel,offer)
        proposal = rule.candidate(path,x,0,sel,offer,before)
        self.assertEqual(rule.route.counts(path)[0],2)
        for target,expected in ((.4,'tail'),(.5,'few_low')):
            result = rule.individual(values+[None]*24,target,ORDER)
            self.assertEqual(result['boards'],24)
            self.assertEqual(result['reason'],expected)
            self.assertEqual((result['shift_pp'],expected),rule.finish(path,x,sel,before,proposal,target))
            moved = rule.individual([v+10 for v in values],target,ORDER)
            self.assertEqual(moved['shift_pp'],result['shift_pp'])
            self.assertAlmostEqual(moved['estimate_pct']-result['estimate_pct'],10)
        for order in (None,[0]*9,[1]*9):
            with self.assertRaises(ValueError):
                rule.individual(values,.5,order)

    def test_existing_and_new_actions(self):
        x = SimpleNamespace(boards=24,se=.3,iqr=.55,lower_gap=1.,upper_gap=1.)
        sel = SimpleNamespace(shift=.03)
        def decide(vals,reason):
            return rule.candidate([relative.ticks(v) for v in vals],x,0,sel,(.125,'weak'),(.05,reason))
        self.assertEqual(decide([0]*21+[1]*3,'rounds_keep'),(.125,'upper_support'))
        self.assertEqual(decide([0]*22+[1]*2,'rounds_keep'),(.05,'rounds_keep'))
        self.assertEqual(decide([0]*13+[1]*11,'weak_center'),(.125,'small_pull'))
        self.assertEqual(decide([0]*12+[1]*12,'weak_center'),(.05,'weak_center'))
        self.assertEqual(decide([0]*12+[1]*12,'dense'),(.05,'dense'))
        with patch.object(rule.route.full,'contrast',return_value=.5):
            self.assertEqual(decide([0]*12+[1]*12,'tail')[1],'wide_core')
            x.iqr = .1
            shift,action = decide([0]*4+[.5]*16+[1]*4,'tail')
            self.assertEqual(action,'many_low')
            self.assertAlmostEqual(shift,.05-x.se/4)
        self.assertEqual(rule.finish([],x,sel,(.05,'tail'),(3.,'wide_core'),.4),(.03,'range'))

    def test_holdout_and_prefix_reuse(self):
        part = next(j for j in study.jobs() if j[0]=='fresh' and j[1][0]=='holdout')
        stage,ctx,(cases,panel,y) = part
        self.assertIsNotNone(ctx[1])
        small = [dict(m,trials=40) for m in cases]
        with patch.object(rule.route.full.tail,'history',side_effect=AssertionError), \
                patch.object(rule.route.full.rank,'excess',side_effect=AssertionError):
            group = study.evaluate((stage,ctx,(small,panel,y)))
            for m,r in zip(small,group):
                single, = study.evaluate((stage,ctx,([m],panel,y)))
                self.assertEqual(single.stops,r.stops)
                self.assertEqual(single.scores,r.scores)
        for p in (.9,1.1):
            other = study.power_panel(panel,p)
            if other is not None:
                a,b = (distributions.moments(v for row in data for v in row) for data in (panel,other))
                self.assertAlmostEqual(a.mean,b.mean,11)
                self.assertAlmostEqual(a.sd,b.sd,11)


class Results(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        study.verify()
        cls.rows = cli.read('conditions')
        cls.su = cli.read('summary')
        cls.loss = cli.read('losses')

    def test_replay_and_stopping(self):
        prev,_ = study.baseline()
        self.assertEqual((len(prev),len(self.rows)),(2396,3876))
        self.assertEqual(sum(r['trials'] for r in self.rows),78480000)
        seen = {}
        for r in self.rows:
            key = r['subset'],study.old.key(r)
            stops = tuple(r[k] for k in ('n24','n36','n48'))
            self.assertEqual(sum(stops),r['trials'])
            self.assertEqual(seen.setdefault((r['sample'],key),stops),stops)
            if r['reference']==101:
                for k in cli.report.FIELDS:
                    self.assertEqual(r['route_'+k],r['shape_'+k])
            if r['sample']=='fresh':
                self.assertIn(r['seed'],study.SEEDS.values())
                continue
            old = prev.pop((r['sample'],r['lane'],key))
            for k in ('trials','seed','n24','n36','n48'):
                self.assertEqual(old[k],r[k])
            for m in study.old.METHODS:
                for k in cli.report.FIELDS:
                    self.assertAlmostEqual(old[m+'_'+k],r[m+'_'+k],delta=study.TOL)
        self.assertFalse(prev)

    def test_frozen_losses(self):
        _,labels = study.baseline()
        for stage,counts in [('dev',(0,0,0)),('fresh',(3,1,1))]:
            rows = [r for r in cli.read('focus') if r['sample']==stage]
            self.assertEqual({(r['subset'],study.old.key(r)):r['flags'].split('+') for r in rows},labels)
            self.assertEqual(len(rows),18)
            self.assertEqual(sum('+' in r['flags'] for r in rows),2)
            for flag,n in zip(('rmse7','rate4','extra9'),counts):
                field = 'exceed_pct' if flag=='rate4' else 'rmse_pp'
                part = [r for r in rows if flag in r['flags']]
                self.assertEqual(len(part),{'rmse7':7,'rate4':4,'extra9':9}[flag])
                self.assertEqual(sum(r['shape_minus_base_'+field]>study.TOL for r in part),n)
                self.assertTrue(all(r['against']==('full' if flag=='extra9' else 'compact') for r in part))

    def test_macro_and_remaining_tradeoffs(self):
        rows = [r for r in self.rows if r['sample']=='fresh' and r['lane']=='holdout'
                and r['subset']=='changed' and r['scenario']!='two_modes']
        self.assertEqual(Counter(r['group'] for r in rows),dict(XMC=32,STM32=28,TalTech=240))
        def get(subset,method='route',group='macro'):
            r, = [r for r in self.su if r['sample']=='fresh' and r['lane']=='holdout'
                  and r['subset']==subset and r['against']==method and r['group']==group]
            return r
        for field in cli.report.FIELDS:
            by_group = [fmean(r['shape_'+field]-r['route_'+field] for r in rows if r['group']==g)
                        for g in study.GROUPS]
            self.assertEqual(sum(x==0 for x in by_group),2)
            self.assertLess(fmean(by_group),0)
            self.assertAlmostEqual(fmean(by_group),get('other300')[field.split('_')[0]+'_delta_pp'])
        for g in study.GROUPS:
            self.assertTrue(get('changed','full',g)['passes'])
        self.assertFalse(get('changed','route','XMC')['passes'])
        self.assertGreater(get('two_modes')['exceed_delta_pp'],0)
        self.assertEqual(get('two_modes')['route_created'],10)
        self.assertTrue(get('two_modes','full')['passes'])

    def test_prior_protection(self):
        for sample,name,want in [('prior','p6',(0,0,0,0)),('replay','main340',(1,1,0,0)),
                                  ('prior','changed',(5,5,5,6)),('fresh','changed',(4,4,7,7))]:
            r, = [r for r in self.loss if r['sample']==sample and r['lane']=='fixed'
                  and r['subset']==name and r['against']=='transfer' and r['group'] in ('macro','pooled')]
            self.assertEqual(tuple(r[k] for k in ('rmse_before','rmse_after','exceed_before','exceed_after')),want)

    def test_posthoc_is_separate(self):
        rows = cli.read('repeat_conditions')
        self.assertEqual((len(rows),sum(r['trials'] for r in rows)),(92,9200000))
        self.assertFalse({r['seed'] for r in rows} & {r['seed'] for r in self.rows})
        self.assertEqual(sum(bool(r['flags']) for r in rows),18)
        for flag,method,field,n in [('rmse7','compact','rmse_pp',0),('rate4','compact','exceed_pct',0),
                                    ('extra9','full','rmse_pp',1)]:
            self.assertEqual(sum(r['shape_'+field]-r[method+'_'+field]>study.TOL
                                 for r in rows if flag in r['flags']),n)
        changes = [round(1000*(r['shape_exceed_pct']-r['route_exceed_pct']))
                   for r in rows if r['scenario']=='two_modes']
        self.assertEqual((len(changes),sum(changes)),(28,43))


class CommandLine(unittest.TestCase):
    def invoke(self,*args,ok=True):
        p = subprocess.run([sys.executable,'-B',str(ROOT/'src/shape.py'),'--format','json',*args],
                           capture_output=True,text=True)
        self.assertEqual(p.returncode,0 if ok else 2,p.stderr)
        if ok:
            return json.loads(p.stdout)

    def test_tables(self):
        self.assertEqual([r['conditions'] for r in self.invoke()][:1],[300])
        self.assertEqual(len(self.invoke('--view','focus')),18)
        self.assertEqual(len(self.invoke('--view','conditions','--subset','stm9')),9)
        self.assertEqual(len(self.invoke('--view','conditions','--sample','replay','--subset','legacy101')),16)
        self.assertEqual(len(self.invoke('--view','repeat','--subset','two_modes')),1)
        self.invoke('--view','repeat','--sample','fresh',ok=False)

    def test_example(self):
        args = ('--scores',str(EXAMPLE),'--target-rmse','0.5')
        r, = self.invoke(*args,'--order',*map(str,ORDER))
        self.assertEqual((r['boards'],r['route_reason'],r['reason']),(24,'tail','few_low'))
        self.assertAlmostEqual(r['estimate_pct'],5.1210481,6)
        self.invoke(*args,ok=False)


if __name__=='__main__':
    unittest.main()
