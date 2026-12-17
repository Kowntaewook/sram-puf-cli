"""Check observation-only routing, paired replays and published comparisons."""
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
import compact_study as old
import correction
import distributions
import refine_study
import relative
import route as cli
import route_adjustment as rule
import route_report as report
import route_study as study

ORDER = list(range(1,10))
EXAMPLE = ROOT/'examples/compact_scores.json'


class Policy(unittest.TestCase):
    def setUp(self):
        self.chosen = SimpleNamespace(shift=.01)
        self.x = SimpleNamespace(boards=24,se=.4,iqr=.5,upper_gap=.5,lower_gap=.5)

    def choose(self,data,reason):
        path = [relative.ticks(a) for a in data]
        return rule.choose(path,self.x,0,self.chosen,(.02,reason))

    def test_edge_boundaries(self):
        data = [0]*7+[.5]*9+[1]*8
        self.assertEqual(rule.counts([0,1,2,3,8,9,10]),(3,4))
        for k in ('weak','tail'):
            shift,reason = self.choose(data,k)
            self.assertEqual(reason,k+'_center')
            self.assertAlmostEqual(shift,.8*.01-.2*(.5-fmean(data)))
            self.assertEqual(self.choose([0]*6+[.5]*10+[1]*8,k),(.02,k))
        self.x.iqr = .499
        self.assertEqual(self.choose(data,'tail'),(.02,'tail'))
        self.assertEqual(self.choose(data,'weak')[1],'weak_center')
        for k in ('dense','spread','trim','unchanged'):
            self.assertEqual(self.choose(data,k),(.02,k))

    def test_rounds_and_range(self):
        self.assertEqual(self.choose([0]*16+[1]*8,'rounds')[1],'rounds_center')
        self.assertEqual(self.choose([0]*15+[1]*9,'rounds')[1],'rounds')
        with patch.object(rule.full,'contrast',return_value=.89):
            self.assertEqual(self.choose([0]*12+[1]*12,'rounds'),(.01,'rounds_keep'))
            self.assertEqual(self.choose([0]*13+[1]*11,'rounds')[1],'rounds')
        with patch.object(rule.full,'contrast',return_value=.9):
            self.assertEqual(self.choose([0]*12+[1]*12,'rounds')[1],'rounds')
        self.x.se = .399
        self.assertEqual(self.choose([0]*16+[1]*8,'rounds')[1],'rounds')
        self.assertEqual(rule.full.finish(self.x,self.chosen,(1.,'weak_center'),.4),(.01,'range'))

    def test_stopped_individual(self):
        scores = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        result = rule.individual(scores+[None]*24,.4,ORDER)
        self.assertEqual((result['refine_reason'],result['reason']),('weak','weak_center'))
        moved = rule.individual([v+4 for v in scores],.4,ORDER)
        self.assertEqual(result['shift_pp'],moved['shift_pp'])
        self.assertAlmostEqual(result['estimate_pct']+4,moved['estimate_pct'])
        path = list(map(relative.ticks,scores))
        x,_,_,_,sel,_,offer = old.predict(path,9,.4,0,None)
        chosen = rule.choose(path,x,0,sel,offer)
        self.assertEqual((result['shift_pp'],result['reason']),rule.full.finish(x,sel,chosen,.4))
        for order in (None,[0]*9,[1]*9):
            with self.assertRaises(ValueError):
                rule.individual(scores,.4,order)
        with self.assertRaises(ValueError):
            rule.individual(scores[:-1],.4,ORDER)

    def test_holdout_uses_training_reference_and_shared_stops(self):
        batch = next(j for j in study.jobs() if j[:2]==('fresh','holdout'))
        self.assertIsNotNone(batch[2])
        cases,panel,y = batch[-1]
        small = [dict(m,trials=40) for m in cases]
        with patch.object(rule.full.tail,'history',side_effect=AssertionError), \
                patch.object(rule.full.rank,'excess',side_effect=AssertionError):
            rows = study.evaluate((*batch[:-1],(small,panel,y)))
            for r,m in zip(rows,small):
                single, = study.evaluate((*batch[:-1],([m],panel,y)))
                self.assertEqual(r.scores,single.scores)
                self.assertEqual(r.stops,single.stops)
        metrics = report.compare(rows,'full',False)
        self.assertEqual(metrics['trials'],160)
        self.assertGreaterEqual(metrics['rmse_mcse_pp'],0.)

    def test_alternate_shape(self):
        panel = [[5+i/10+j/30 for i in range(84)] for j in range(3)]
        other = study.atan_panel(panel)
        a,b = (distributions.moments(x for row in p for x in row) for p in (panel,other))
        self.assertAlmostEqual(a.mean,b.mean,12)
        self.assertAlmostEqual(a.sd,b.sd,12)
        self.assertNotAlmostEqual(a.kurtosis,b.kurtosis,3)


class Results(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        study.verify()
        cls.rows = cli.read('conditions')
        cls.summary = cli.read('summary')
        cls.losses = cli.read('transfer')

    def test_frozen_eight(self):
        _,focus = study.baseline()
        self.assertEqual(focus,{(refine_study.P6,9,s,t) for s in ('light','lower') for t in correction.TARGETS})
        events = cli.read('events')
        self.assertEqual({study.key(r) for r in events},focus)
        self.assertEqual(Counter((r['draw'],r['edge']) for r in events),{(12963,10):4,(19764,6):4})
        for r in events:
            self.assertEqual(r['full_error_pp'],r['route_error_pp'])
            self.assertLess(abs(r['route_error_pp']),abs(r['compact_error_pp']))
        prior = next(r for r in self.losses if r['sample']=='prior' and r['lane']=='fixed'
                     and r['subset']=='changed' and r['group']=='macro')
        self.assertEqual((prior['rmse_full'],prior['rmse_compact'],prior['rmse_route']),(5,13,5))
        self.assertEqual((prior['rmse_new_vs_full'],prior['rmse_resolved_vs_compact']),(0,8))

    def test_replay_and_counts(self):
        previous,_ = study.baseline()
        self.assertEqual(len(self.rows),2396)
        self.assertEqual(sum(r['trials'] for r in self.rows),48880000)
        for r in self.rows:
            self.assertEqual(r['n24']+r['n36']+r['n48'],r['trials'])
            if r['sample']=='fresh':
                self.assertNotIn(r['seed'],(*old.policy.SEEDS.values(),20261216,20261217))
                continue
            saved = previous['replay' if r['sample']=='replay' else r['lane'],study.key(r)]
            for suffix in ('rmse_pp','exceed_pct'):
                self.assertAlmostEqual(saved[suffix],r['compact_'+suffix],11)
                self.assertAlmostEqual(saved['full_'+suffix],r['full_'+suffix],11)
                if r['reference']==101:
                    self.assertEqual(r['route_'+suffix],r['full_'+suffix])

    def test_fresh_macro_and_exceptions(self):
        rows = [r for r in self.rows if r['sample']=='fresh' and r['lane']=='holdout']
        main = [r for r in rows if r['subset']=='changed']
        self.assertEqual(Counter(r['group'] for r in main),{'XMC':36,'STM32':32,'TalTech':260})
        def summary(method):
            return next(r for r in self.summary if r['sample']=='fresh' and r['lane']=='holdout'
                        and r['subset']=='changed' and r['against']==method and r['group']=='macro')
        for name,unit,wins,losses in (('rmse','pp',23,7),('exceed','pct',6,4)):
            metric = name+'_'+unit
            avg = fmean(fmean(r['route_'+metric] for r in main if r['group']==g)
                        for g in study.policy.GROUPS)
            self.assertAlmostEqual(avg,summary('full')['route_'+metric],12)
            changed = [r for r in main if abs(r['route_'+metric]-r['full_'+metric])>study.TOL]
            self.assertEqual(len(changed),wins)
            self.assertEqual({r['scenario'] for r in changed},{'two_modes'})
            self.assertEqual(summary('full')[name+'_losses'],0)
            self.assertEqual(summary('compact')[name+'_losses'],losses)
        for subset,n in (('original',0),('stress',0),('peaks',1),('atan',8)):
            self.assertEqual(sum(r['route_rmse_pp']-r['full_rmse_pp']>study.TOL
                                 for r in rows if r['subset']==subset),n)

    def test_cli(self):
        cmd = [sys.executable,'-B',str(ROOT/'src/route.py'),'--format','json']
        self.assertEqual(len(json.loads(subprocess.check_output(cmd+['--view','events']))),8)
        self.assertEqual(len(json.loads(subprocess.check_output(cmd))),4)
        replay = cmd+['--view','conditions','--sample','replay','--subset']
        for subset,n in (('main340',340),('changed',328),('legacy101',16)):
            self.assertEqual(len(json.loads(subprocess.check_output(replay+[subset]))),n)
        single = cmd+['--scores',str(EXAMPLE)]
        self.assertNotEqual(subprocess.run(single,capture_output=True).returncode,0)
        result = json.loads(subprocess.check_output(single+['--order',*map(str,ORDER)]))
        self.assertEqual(result[0]['reason'],'weak_center')


if __name__=='__main__':
    unittest.main()
