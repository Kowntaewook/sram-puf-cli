"""Check the stopped prefix, the three controls, the frozen replay and the CLI."""
from collections import Counter, defaultdict
from decimal import Decimal
import json
from pathlib import Path
from statistics import fmean, median, stdev, variance
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

import margin
import relative
import residual as cli
import residual_adjustment as rule
import residual_study as study

ORDER = list(range(1,10))
EXAMPLE = ROOT/'examples/residual_scores.json'


class Policy(unittest.TestCase):
    def test_first_gain_and_range(self):
        values = json.loads(EXAMPLE.read_text(),parse_float=Decimal)
        path = list(map(relative.ticks,values))
        first,rest = rule.previous.split(path,0)
        self.assertTrue(rule.tight(first,rest))
        self.assertFalse(rule.tight(rest,first))
        self.assertFalse(rule.tight([1]*8,[2]*16))
        self.assertAlmostEqual(rule.separation(first,rest),(median(first)-median(rest))/relative.SCALE)
        for slot in range(9):
            a,b = rule.previous.split(path,slot)
            self.assertEqual(rule.tight(a,b),4*variance(a)<variance(b))
        r = cli.individual(values+[None]*24,ORDER)
        self.assertEqual((r['boards'],r['unused'],r['reason']),(24,24,'first_gain'))
        self.assertEqual(r['shift_pp'],r['margin_shift_pp']*1.25)
        self.assertEqual(r['margin_pct'],margin.individual(values,ORDER)['estimate_pct'])
        moved = cli.individual([v+10 for v in values],ORDER)
        self.assertEqual(r['shift_pp'],moved['shift_pp'])
        x,early,*_ = cli.compact_study.predict(path,9,.4,0,None)
        old = (-x.upper_gap,'unchanged')
        self.assertEqual(rule.decide(path,x,9,0,early,.5,old,old,.4),old)
        for ref,slot in ((101,0),(9,None)):
            self.assertEqual(rule.decide(path,x,ref,slot,early,.5,old,old,.4),old)
        with self.assertRaises(ValueError):
            rule.decide(path[:-1],x,9,0,early,.5,old,old,.4)

    def test_same_stop_different_target(self):
        values = [4.45,3.9,3.28,4.39,3.52,4.19,3.83,3.8,3.71,4.19,3.85,4.03,
                  3.96,3.95,3.35,7.9,3.14,3.45,8.1,3.39,3.33,8.5,8.1,8.4]
        train = 'STM32+TalTech'
        a,b = [cli.individual(values,ORDER,t,train) for t in (.4,.5)]
        self.assertEqual((a['reason'],b['reason']),('peak_hold','upper_limit'))
        self.assertEqual(a['margin_pct'],b['estimate_pct'])
        self.assertEqual(a['estimate_pct'],margin.individual(values,ORDER,.4,train)['shape_pct'])

    def test_late_skew(self):
        for n,hi,step in [(36,4,.5),(48,5,.7)]:
            values = [hi]*4+[1,1+step]*((n-4)//2)
            r = cli.individual(values+[None]*(48-n),ORDER,.2)
            self.assertEqual((r['reason'],r['boards']),('late_skew',n))
            mu,sd = fmean(values),stdev(values)
            skew = fmean(((v-mu)/sd)**3 for v in values)
            self.assertAlmostEqual(r['estimate_pct']-r['margin_pct'],
                                   min(1.,max(-1.,skew-1.75))*r['se_pp']/4)
            self.assertLessEqual(abs(r['shift_pp']-r['margin_shift_pp']),r['se_pp']/4+1e-15)

    def test_batch_equivalence(self):
        seen = set()
        for stage,ctx,(cases,panel,y) in study.jobs():
            if stage!='fresh' or ctx[0] in seen or cases[0]['panel']!='XMC2016':
                continue
            seen.add(ctx[0])
            small = [dict(m,trials=40) for m in cases]
            batch = study.evaluate((stage,ctx,(small,panel,y)))
            for m,r in zip(small,batch):
                alone, = study.evaluate((stage,ctx,([m],panel,y)))
                self.assertEqual(r.scores,alone.scores)
                self.assertEqual(r.detail,alone.detail)
            if len(seen)==2:
                break
        self.assertEqual(seen,{'fixed','holdout'})


class Results(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        study.verify()
        cls.rows = cli.read('conditions')
        cls.events = cli.read('events')
        cls.su = cli.read('summary')

    def summary(self,sample,subset,against='margin',lane='fixed',group='macro',candidate='residual'):
        row, = [r for r in self.su if r['candidate']==candidate and (r['sample'],r['subset'],r['against'],r['lane'],r['group'])
                ==(sample,subset,against,lane,group)]
        return row

    def test_published_replay(self):
        self.assertEqual(Counter((r['sample'],r['lane']) for r in self.rows),cli.report.SIZES)
        old = {(r['sample'],r['lane'],r['subset'],cli.report.key_of(r)):r for r in margin.read('conditions')}
        for r in self.rows:
            self.assertEqual(r['n24']+r['n36']+r['n48'],r['trials'])
            if r['sample'] in ('fresh','confirm','check'):
                self.assertEqual(r['trials'],20000)
                continue
            stage = {'dev1':'fresh','dev2':'confirm'}.get(r['sample'],r['sample'])
            prev = old[stage,r['lane'],r['subset'],cli.report.key_of(r)]
            for k in ('n24','n36','n48','seed','trials','margin_rmse_pp','margin_exceed_pct'):
                self.assertEqual(prev[k],r[k])
        for s in ('dev1','dev2'):
            z = self.summary(s,'changed','shape','holdout')
            self.assertEqual((z['rmse_previous_losses'],z['exceed_previous_losses']),(2,4))
            self.assertEqual(self.summary(s,'focus5','shape','holdout')['conditions'],5)

    def test_decomposition(self):
        def key(r):
            return r['sample'],r['lane'],r['subset'],cli.report.key_of(r)
        by = defaultdict(list)
        for d in self.events:
            by[key(d)].append(d)
        for r in self.rows:
            events = by.pop(key(r),[])
            for k in rule.ACTIONS:
                part = [d for d in events if d['action']==k]
                self.assertEqual(sum(d['hits'] for d in part),r[k])
                self.assertAlmostEqual(sum(d['mse_delta_pp2'] for d in part),
                                       r['residual_rmse_pp']**2-r['without_'+k+'_rmse_pp']**2,places=11)
                self.assertAlmostEqual(100*sum(d['created']-d['saved'] for d in part)/r['trials'],
                                       r['residual_exceed_pct']-r['without_'+k+'_exceed_pct'])
            self.assertAlmostEqual(100*sum(d['vs_shape_created']-d['vs_shape_saved'] for d in events)/r['trials'],
                                   r['residual_exceed_pct']-r['shape_exceed_pct'])
        self.assertFalse(by)

    def test_legacy_and_ablation(self):
        for sample,subset,against,lane,n in [('replay','main340','transfer','fixed',340),
                                            ('prior','p6','transfer','fixed',8),
                                            ('focus','stm9','compact','holdout',9),
                                            ('focus','extra9','full','holdout',9)]:
            for candidate in cli.report.CANDIDATES:
                r = self.summary(sample,subset,against,lane,candidate=candidate)
                self.assertEqual(r['conditions'],n)
                pair = (1,int(candidate=='residual')) if n==340 else (0,0)
                self.assertEqual((r['rmse_losses'],r['exceed_losses']),pair)

    def test_primary_averages(self):
        for sample in ('fresh','confirm','check'):
            for lane in ('fixed','holdout'):
                part = [r for r in self.rows if r['sample']==sample and r['lane']==lane
                        and cli.matches(r,'changed')]
                self.assertEqual(len(part),328)
                for candidate in cli.report.CANDIDATES:
                    z = self.summary(sample,'changed',lane=lane,candidate=candidate)
                    for field in cli.report.FIELDS:
                        delta = fmean(fmean(r[candidate+'_'+field]-r['margin_'+field]
                                           for r in part if r['group']==g) for g in study.GROUPS)
                        self.assertAlmostEqual(delta,z[field.split('_')[0]+'_delta_pp'])
                        self.assertLess(delta,0)
        for sample,losses in [('fresh',0),('confirm',2),('check',0)]:
            z = self.summary(sample,'focus5','shape','holdout')
            self.assertEqual((z['rmse_losses'],z['exceed_losses']),(0,losses))
        z = self.summary('check','changed',candidate='without_first_gain')
        self.assertEqual((z['rmse_losses'],z['exceed_losses']),(0,0))

    def test_cli(self):
        def invoke(*args,ok=True):
            res = subprocess.run([sys.executable,'-B',str(ROOT/'src/residual.py'),'--format','json',*args],
                                 capture_output=True,text=True)
            self.assertEqual(res.returncode,0 if ok else 2,res.stderr)
            if ok:
                return json.loads(res.stdout)
        self.assertEqual([r['conditions'] for r in invoke()],[328,36,32,260])
        self.assertEqual(len(invoke('--view','conditions','--sample','dev1','--subset','focus5')),5)
        events = invoke('--view','events','--subset','rf2','--lane','holdout')
        self.assertEqual({r['boards'] for r in events},{24,36,48})
        args = ('--scores',str(EXAMPLE),'--order',*map(str,ORDER))
        a, = invoke(*args)
        b, = invoke(*args,'--candidate','without_first_gain')
        self.assertEqual(a['reason'],'first_gain')
        self.assertEqual(a['margin_pct'],b['estimate_pct'])
        invoke('--scores',str(EXAMPLE),ok=False)
        invoke('--view','conditions','--candidate','residual',ok=False)
        invoke('--view','events','--against','margin',ok=False)


if __name__=='__main__':
    unittest.main()
