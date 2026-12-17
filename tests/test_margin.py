"""Margin policy, CLI, training isolation and published validation results."""
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path
from statistics import fmean, variance
import subprocess
import sys
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

import compact_study
import margin as cli
import margin_adjustment as rule
import margin_study as study
import relative

ORDER = list(range(1,10))
EXAMPLE = ROOT/'examples/margin_scores.json'


class Policy(unittest.TestCase):
    def test_balanced_split_and_ties(self):
        for slot in range(9):
            for n in (24,36,48):
                scores = [relative.ticks((i*7+slot)%11) for i in range(n)]
                a,b = rule.split(scores,slot)
                self.assertEqual(len(a),n//3)
                self.assertEqual(rule.lower_variance(scores,slot),variance(a)<variance(b))
                wins = sum((v>w)+.5*(v==w) for v in a for w in b)
                self.assertEqual(rule.strong_rank(scores,slot),wins>=.75*len(a)*len(b))
        # One win and one tie per two comparisons.
        mask = rule.full.rank.MASKS[0]
        vals = iter([0,1]*8)
        path = [1 if mask[i%12] else next(vals) for i in range(24)]
        self.assertTrue(rule.strong_rank(path,0))
        self.assertTrue(rule.lower_variance(path,0))
        self.assertFalse(rule.lower_variance([1]*24,0))
        with self.assertRaises(ValueError):
            rule.split(path,9)

    def test_variance_hold_and_target_reuse(self):
        x = SimpleNamespace(boards=24,se=.3,iqr=.7,lower_gap=2,upper_gap=1)
        early = SimpleNamespace(reason='shape')
        mask = rule.full.rank.MASKS[0]
        scores = [1 if mask[i%12] else i for i in range(24)]
        route,shape = (.02,'rounds_keep'),(-.05,'upper_support')
        self.assertEqual(rule.propose(scores,x,9,0,early,1.,route,shape),(.02,'variance_hold'))
        self.assertEqual(rule.propose([1]*24,x,9,0,early,1.,route,shape),shape)
        self.assertEqual(rule.propose(scores,x,101,0,early,1.,route,shape),shape)
        x.se = .75*.4
        step = (.125,'trim_excess')
        self.assertEqual(rule.finish(x,.4,shape,step),step)
        self.assertEqual(rule.finish(x,.5,shape,step),shape)
        self.assertEqual(rule.finish(x,.4,shape,(3.,'trim_excess')),shape)

    def test_unchanged_prefix_and_legacy_cli(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        for train in cli.TRAIN:
            r = cli.individual(values+[None]*24,ORDER,.5,train)
            moved = cli.individual([v+10 for v in values],ORDER,.5,train)
            self.assertEqual((r['boards'],r['unused']),(24,24))
            self.assertEqual(r['shift_pp'],moved['shift_pp'])
            if train=='STM32+TalTech':
                self.assertEqual(r['reason'],'upper_limit')
                trimmed = fmean(sorted(values)[4:-4])
                self.assertAlmostEqual(r['estimate_pct'],trimmed+r['se_pp']/2)
            if train=='XMC2015':
                old = rule.previous.individual(values,.5,ORDER)
                self.assertEqual(old['estimate_pct'],r['shape_pct'])
        for order in (None,[1]*9,[0]*9):
            with self.assertRaises(ValueError):
                cli.individual(values,order,.5)
        with self.assertRaises(ValueError):
            cli.source_for('unknown')

    def test_batch_matches_each_target_and_individual(self):
        chosen = set()
        for job in study.jobs():
            stage,ctx,(cases,panel,y) = job
            group = study.old.old.policy.PANELS[cases[0]['panel']]
            if stage!='fresh' or ctx[0]!='holdout' or group in chosen:
                continue
            if cases[0]['scenario']!='sd_2' and group=='TalTech':
                continue
            chosen.add(group)
            train = '+'.join(g for g in study.GROUPS if g!=group)
            self.assertEqual(cli.source_for(train),ctx[1])
            small = [dict(case,trials=40) for case in cases]
            block = study.evaluate((stage,ctx,(small,panel,y)))
            flat = [v for row in panel for v in row]
            indices,slot = study.old.old.paired.assignments(len(panel),small[0]['seed'],1)[0]
            values = [flat[i] for i in indices]
            ticks = list(map(relative.ticks,values))
            order = ORDER.copy()
            order[0],order[slot] = order[slot],order[0]
            for case,r in zip(small,block):
                alone, = study.evaluate((stage,ctx,([case],panel,y)))
                self.assertEqual(r.scores,alone.scores)
                self.assertEqual(r.counts,alone.counts)
                z = cli.individual(values,order,r.target,train)
                pred = compact_study.predict(ticks,9,r.target,slot,ctx[1])
                prefix = ticks[:pred[0].boards]
                options = study.candidates(prefix,9,slot,ctx[1].width,pred,r.target)
                result = study.decisions(prefix,pred,options,r.target)
                self.assertEqual(result[-1],(z['shift_pp'],z['reason']))
            if len(chosen)==3:
                break
        self.assertEqual(chosen,set(study.GROUPS))


class Results(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        study.verify()
        cls.rows = cli.read('conditions')
        cls.su = cli.read('summary')
        cls.ev = cli.read('events')

    def summary(self,sample,subset,group='macro',method='shape',lane='holdout'):
        r, = [r for r in self.su if r['sample']==sample and r['lane']==lane
              and r['subset']==subset and r['against']==method and r['group']==group]
        return r

    def test_replay_and_default_calibration(self):
        self.assertEqual(Counter((r['sample'],r['lane']) for r in self.rows),cli.report.SIZES)
        self.assertEqual(sum(r['trials'] for r in self.rows),58520000)
        for r in self.rows:
            self.assertEqual(r['n24']+r['n36']+r['n48'],r['trials'])
            if r['lane']=='fixed':
                self.assertEqual(sum(r[k] for k in rule.ACTIONS),0)
                for f in cli.report.FIELDS:
                    self.assertEqual(r['margin_'+f],r['shape_'+f])
        for sample,ss,b,l,want in [('replay','main340','transfer','fixed',(1,0)),
                                   ('prior','p6','transfer','fixed',(0,0)),
                                   ('focus','stm9','compact','holdout',(0,0)),
                                   ('focus','extra9','full','holdout',(0,0))]:
            r = self.summary(sample,ss,method=b,lane=l)
            self.assertEqual((r['rmse_losses'],r['exceed_losses']),want)

    def test_both_assignments(self):
        for sample in ('fresh','confirm'):
            for subset,n in [('other300',300),('changed',328)]:
                rr = [r for r in self.rows if r['sample']==sample and r['lane']=='holdout'
                      and cli.matches(r,subset)]
                self.assertEqual(len(rr),n)
                self.assertEqual({r['seed'] for r in rr},{20270212 if sample=='fresh' else 20270213})
                macro = self.summary(sample,subset)
                self.assertEqual((macro['rmse_losses'],macro['exceed_losses']),(2,4))
                for field in cli.report.FIELDS:
                    diffs = []
                    for group in study.GROUPS:
                        delta = fmean(r['margin_'+field]-r['shape_'+field] for r in rr if r['group']==group)
                        if group=='STM32':
                            self.assertEqual(delta,0)
                        else:
                            self.assertLess(delta,0)
                        diffs.append(delta)
                    self.assertAlmostEqual(macro[field.split('_')[0]+'_delta_pp'],fmean(diffs))

    def test_contributions_and_first_round(self):
        for sample,created,held in [('dev',10,10),('repeat',43,42),('fresh',3,3),('confirm',7,6)]:
            rows = [r for r in self.ev if r['sample']==sample and r['lane']=='holdout'
                    and cli.matches(r,'xmc05')]
            self.assertEqual(sum(r['restore_upper'] for r in rows),created)
            self.assertEqual(sum(r['restore_lower'] for r in rows),0)
            self.assertEqual(sum(r['saved'] for r in rows if r['action']=='variance_hold'),held)
            r = self.summary(sample,'xmc05')
            self.assertAlmostEqual(sum(d['mse_delta_pp2'] for d in rows),
                                   r['margin_rmse_pp']**2-r['before_rmse_pp']**2)
            self.assertAlmostEqual(sum(d['created']-d['saved'] for d in rows),
                                   r['exceed_delta_pp']*r['trials']/100)

    def test_cli(self):
        def invoke(*args,ok=True):
            res = subprocess.run([sys.executable,'-B',str(ROOT/'src/margin.py'),'--format','json',*args],
                                 capture_output=True,text=True)
            self.assertEqual(res.returncode,0 if ok else 2,res.stderr)
            if ok:
                return json.loads(res.stdout)
        self.assertEqual([r['conditions'] for r in invoke()],[300,32,28,240])
        self.assertEqual(len(invoke('--view','conditions','--sample','focus','--subset','extra9')),9)
        args = ('--scores',str(EXAMPLE),'--target-rmse','0.5','--train','STM32+TalTech')
        self.assertEqual(invoke(*args,'--order',*map(str,ORDER))[0]['reason'],'upper_limit')
        invoke(*args,ok=False)
        invoke('--sample','confirm','--lane','fixed',ok=False)


if __name__=='__main__':
    unittest.main()
