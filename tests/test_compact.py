"""Hardware split, independent predictions and exact paired ablations."""
from collections import Counter
from decimal import Decimal
import json
import math
from pathlib import Path
from statistics import fmean
import subprocess
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import boot
import compact as cli
import compact_policy as p
import compact_study as study
import refine_adjustment as rule
import relative

EXAMPLE = ROOT/'examples/refine_scores.json'
ORDER = list(range(1,10))


class Split(unittest.TestCase):
    def test_reference_inputs(self):
        # Re-fit from a single panel to verify the original calculation.
        source = p.fit_panel(boot.load_scores('XMC2015')['no_first'])
        h = rule.tail.history()
        self.assertEqual(source,p.Source(h.width,h.lower,h.upper,rule.rank.excess()))
        self.assertEqual(Counter(p.PANELS.values()),{'XMC':1,'STM32':1,'TalTech':5})
        self.assertNotIn('XMC2015',p.PANELS)
        for fold in p.GROUPS:
            train = [g for g in p.GROUPS if g!=fold]
            # All held-out keys are deliberately absent.
            data = {name:[[j*i for i in range(84)]] for j,(name,g) in enumerate(p.PANELS.items(),1)
                    if g!=fold}
            fitted = p.fit(data,train)
            expected = [p.fit_panel(rows).width for rows in data.values()]
            if fold=='TalTech':
                self.assertEqual(fitted.width,fmean(expected))
            else:
                self.assertEqual(fitted.width,(expected[0]+fmean(expected[1:]))/2)

    def test_no_historical_read_or_label_dependence(self):
        source = p.fit_panel(boot.load_scores('XMC2015')['no_first'])
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        path = list(map(relative.ticks,values))
        prior = study.old.predict(path,9,.4,0)
        with patch.object(rule.tail,'history',side_effect=AssertionError), \
                patch.object(rule.rank,'excess',side_effect=AssertionError):
            self.assertEqual(prior,study.predict(path,9,.4,0,source))
            self.assertEqual(prior,study.predict(path+[0]*24,9,.4,0,source))
            with self.assertRaises(ValueError):
                study.predict(path,101,.4,0,source)
        x,_,_,_,chosen,_,offer = prior
        self.assertEqual(rule.finish(x,chosen,offer,.4)[1],'spread')
        self.assertEqual(rule.finish(x,chosen,offer,.3)[1],'near')

    def test_no_borrowing_from_other_families(self):
        class Fake:
            def __init__(self,cost):
                self.cost = cost

            def hits(self,k):
                return int(k!='weak')

            def delta(self,mask):
                return (self.cost if 'trim' in mask else 0.,float('tail' in mask))
        data = {'XMC':[Fake(-1)]*100,'STM32':[Fake(.01)]}
        selected,naive,grid = p.choose(p.GROUPS[:2],data)
        self.assertEqual(len(grid),64)
        self.assertEqual(selected,('rounds','spread','dense'))
        self.assertEqual(naive,('rounds','spread','weak','dense'))
        with self.assertRaises(ValueError):
            p.choose(p.GROUPS[:2],dict(data,TalTech=[Fake(-1)]))


class Ablations(unittest.TestCase):
    def test_direct_scores_all_combinations(self):
        meta = dict(panel='STM32',reference=9,target_rmse_pp=.25,scenario='test',family='shape',
                    sample='main',trials=60,seed=1)
        condition = study.Score(meta)
        events = []
        for j in range(60):
            k = p.RULES[j%6]
            x = SimpleNamespace(boards=24,mean=(j%9)/8,se=.08,lower_gap=2,upper_gap=2)
            selected = SimpleNamespace(shift=0.)
            shift = .375 if j%7 else -.125
            pred = x,None,selected,None,selected,'keep',(shift,k)
            condition.add(j,pred,0.,x.mean,x.mean)
            events.append((k,x.mean,x.mean-shift))
        condition.finish()
        for mask in p.MASKS:
            for omit in (None,0,11,19):
                losses = [raw if k in mask else final for j,(k,raw,final) in enumerate(events)
                          if j//condition.size!=omit]
                a,b = condition.score(mask,omit)
                self.assertAlmostEqual(a,math.sqrt(fmean(x*x for x in losses)),14)
                self.assertEqual(b,100*sum(abs(x)>.25 for x in losses)/len(losses))
        for k,(_,created,saved) in condition.counts.items():
            self.assertEqual(created-saved,condition.total[k][1])


class CompactCLI(unittest.TestCase):
    def test_real_proposal_branches(self):
        import compact_adjustment as candidate
        # Direct comparison with the frozen action dispatch, including ties and
        # selector fallback when transfer was already selected.
        hits = set()
        for data in ([5]*9+[6]*15,[4.995]+[5]*8+[5.5]*14+[5.505],list(range(24)),
                     [1]*12+[2]*11+[50],list(rule.rank.MASKS[0])*2):
            prefix = [int(x*relative.SCALE) for x in data]
            for slot in (0,1,8):
                for kind in ('damp','peaks','wide','recenter'):
                    for w in (.2,2):
                        x = SimpleNamespace(boards=24,iqr=w,se=.1,upper_gap=1.,lower_gap=1.)
                        c,d = rule.rank.Decision('hold',.01),rule.rank.Decision(kind,.02)
                        for chosen in (d,c):
                            offer = rule.proposal(prefix,x,9,slot,c,d,chosen,.57)
                            hits.add(offer[1])
                            expected = (chosen.shift,'unchanged') if offer[1]=='weak' else offer
                            self.assertEqual(expected,candidate.proposal(prefix,x,slot,c,d,chosen))
        self.assertTrue(set(p.RULES)<=hits)

    def test_scores(self):
        import compact_adjustment as candidate
        values = json.loads((ROOT/'examples/compact_scores.json').read_text(),parse_float=Decimal)
        before = rule.individual(values,9,.4,ORDER)
        self.assertEqual(before['reason'],'weak')
        after = candidate.individual(values+[None]*24,.4,ORDER)
        self.assertEqual(after['shift_pp'],before['selector_shift_pp'])
        self.assertNotEqual(after['shift_pp'],before['shift_pp'])
        self.assertEqual(after['boards'],24)
        for target in (.3,.4):
            data = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
            before = rule.individual(data,9,target,ORDER)
            after = candidate.individual(data,target,ORDER)
            for k in ('boards','reason','shift_pp','estimate_pct'):
                self.assertEqual(before[k],after[k])
        for order in (None,[1]*9,list(range(9))):
            with self.assertRaises(ValueError):
                candidate.individual(values,.4,order)

    def test_folds_and_frozen_selections(self):
        import compact_adjustment as candidate
        study.verify()
        splits = cli.read('splits')
        self.assertEqual([r['fold'] for r in splits],list(study.FOLDS))
        grid = cli.read('grid')
        self.assertEqual(len(grid),256)
        for row in splits:
            fold = row['fold']
            self.assertNotIn(fold,row['train'].split('+'))
            self.assertEqual(row['reference_source'],'XMC2015' if fold==study.FIXED else 'train')
            if fold!=study.FIXED:
                self.assertEqual(row['training_conditions']+row['test_conditions'],328)
            else:
                self.assertEqual(row['removed'],p.label(candidate.REMOVED))
            allowed = [r for r in grid if r['fold']==fold and r['observed'] and r['passes']]
            self.assertEqual(row['kept'],min(r['kept'] for r in allowed))
            self.assertEqual([r['removed'] for r in allowed if r['chosen']],[row['removed']])
        self.assertEqual(len(cli.read('gaps')),18)

    def test_macro_and_legacy(self):
        conditions = cli.read('conditions')
        self.assertEqual(Counter(r['lane'] for r in conditions),dict(holdout=656,fixed=656,replay=372))
        legacy = [r for r in conditions if r['reference']==101]
        self.assertEqual(len(legacy),16)
        for r in legacy:
            self.assertEqual((r['rmse_pp'],r['exceed_pct']),(r['full_rmse_pp'],r['full_exceed_pct']))
        for r in cli.read('summary'):
            if r['method']!='compact' or r['group']=='pooled':
                continue
            subset = [x for x in conditions if x['lane']==r['lane'] and x['reference']==9
                      and x['subset']==r['subset'] and r['group'] in (x['group'],'macro')]
            self.assertEqual(len(subset),r['conditions'])
            for field in ('rmse_pp','exceed_pct','full_rmse_pp','full_exceed_pct'):
                macro = fmean(fmean(x[field] for x in subset if x['group']==g)
                              for g in {x['group'] for x in subset})
                self.assertAlmostEqual(macro,r[field],12)

    def test_preservation_and_scope(self):
        summary = [r for r in cli.read('summary') if r['method']=='compact'
                   and r['subset']=='changed' and r['group'] in p.GROUPS]
        self.assertEqual([r['passes'] for r in summary if r['lane']=='holdout'],[0,0,0])
        self.assertEqual([r['passes'] for r in summary if r['lane']=='fixed'],[1,1,1])
        losses = {r['lane']:r for r in cli.read('transfer') if r['group']=='all'}
        for lane,expected in (('replay',(340,1,6,0,0)),('fixed',(328,5,13,5,5))):
            r = losses[lane]
            self.assertEqual((r['conditions'],r['rmse_before'],r['rmse_after'],
                              r['exceed_before'],r['exceed_after']),expected)
        for row in cli.read('ablations'):
            if row['lane']=='fixed' and row['removed']=='weak' and row['subset']=='changed':
                self.assertEqual(row['hits'],2200 if row['group'] in ('TalTech','macro') else 0)

    def test_cli(self):
        cmd = [sys.executable,'-B',str(ROOT/'src/compact.py'),'--format','json']
        result = subprocess.check_output(cmd+['--view','gaps','--group','TalTech'])
        self.assertEqual(len(json.loads(result)),6)
        single = cmd+['--scores',str(ROOT/'examples/compact_scores.json')]
        self.assertNotEqual(subprocess.run(single,capture_output=True).returncode,0)
        result = subprocess.check_output(single+['--order',*map(str,ORDER)])
        self.assertEqual(json.loads(result)[0]['mode'],'compact')


if __name__=='__main__':
    unittest.main()
