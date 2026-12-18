"""Regression tests for the XMC rank selector and its paired holdouts."""
import json
import math
from pathlib import Path
from statistics import NormalDist
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import rank48_method as method
import rank48_guard as policy
import rank48_report as report
from rank48_report import read, key, by_cell

try:
    import numpy as np
    import rank48_study as study
    import rank48_followup as early
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


class Decisions(unittest.TestCase):
    def test_safeguards(self):
        for sign in (-1,1):
            self.assertTrue(method.choose(sign*.01,sign*.16,.05,-.20))
            self.assertFalse(method.choose(sign*.01,sign*.15,.05,-.20))
            self.assertFalse(method.choose(sign*.01,-sign*.16,.05,-.20))
            self.assertFalse(method.choose(sign*.011,sign*.16,.05,-.20))
            self.assertFalse(method.choose(sign*.01,sign*.16,.05,-.29))
        self.assertFalse(method.choose(0,1.,.2,-.20))

    def test_cli(self):
        def call(*args):
            return subprocess.run([sys.executable,'-BS','src/rank48.py','--format','json',*args],
                                  capture_output=True,cwd=ROOT,text=True)
        args = ['--input','examples/center48.json','--total','143','--target-rmse','.5','--stop','24']
        self.assertEqual(call(*args).returncode,2)
        self.assertEqual(call(*args,'--source','XMC2015','--omit','any').returncode,2)
        self.assertEqual(call('--schedule','--source','XMC2016').returncode,2)
        r, = json.loads(call(*args,'--source','XMC2015','--omit','block_02').stdout)
        self.assertEqual((r['method'],r['rank_omitted'],r['union_boards']),('protected','block_02',24))
        self.assertEqual(r['fallback'],r['moderate_boards']>=12)
        rows = json.loads(call('--view','omissions','--source','XMC2015','--omit','any').stdout)
        self.assertEqual([(r['group'],r['cells']) for r in rows],[('XMC2016',880)]*2)
        rows = json.loads(call('--view','diagnosis','--group','remaining9').stdout)
        self.assertEqual(len(rows),9)
        rows = json.loads(call('--view','diagnosis','--family','holdout').stdout)
        self.assertEqual(len(rows),8)
        self.assertEqual(call(*args,'--source','XMC2015','--family','holdout').returncode,2)

    @unittest.skipIf(np is None,'NumPy required')
    def test_moments(self):
        # Four changes. Two wins, one loss and one tied absolute error.
        b,r = np.array([1.,-2.,3.,4.,-1.]),np.array([3.,3.,2.,-4.,-2.])
        picks = [np.zeros(5,bool),np.array([1,1,1,1,0],bool)]
        rows = dict(study.moments(np.zeros(5),b,r,picks,np.full(5,3.),False))
        v = rows[1]
        e = np.where(picks[1],b,r)
        self.assertEqual((v[6].sum(),v[7].sum()),(2,1))
        self.assertEqual([x.sum() for x in v[10:13]],[2,1,4])
        self.assertEqual(v[9].sum(),2)
        for x,d in zip(v[13:16],(e-r,e**2-r**2,abs(e)-abs(r)),strict=True):
            np.testing.assert_array_equal(x,d*d)

    @unittest.skipIf(np is None,'NumPy required')
    def test_live_and_paired(self):
        study.verify()
        for p in method.PANELS:
            source, = [q for q in method.PANELS if q!=p]
            ids,cols = study.draw(p,3081,250)
            w = study.old.WINDOWS[0]
            f,x,v,stops = study.assignments(p,w,ids,cols)
            with np.load(study.boot.DATA/(p.lower()+'.npz')) as df:
                a = df['counts'][:,df['windows'].tolist().index(w)].astype(float)
                pairs = 100*a/study.boot.metadata(p)['bits']
            for t,ns in stops.items():
                n = method.PREFIX[t]
                med,features = study.base.profiles(p,w,f,ids,x,v,t,ns)
                scores = dict(study.scores(p,w,f,ids,x,v,stops))
                for o,b,r,picks,half in study.decisions(features,t,source,['none','block_02'],True):
                    for i,m in enumerate((method.METHODS+study.ABLATIONS)[:len(picks)]):
                        row = scores[p+'_'+w,t,'all',m,o,source]
                        e = med-f.mean()+np.where(picks[i],b,r)
                        self.assertAlmostEqual(row[1],e.sum())
                        self.assertAlmostEqual(row[2],e@e)
                        self.assertEqual(row[6],picks[i].sum())
                    for flag in (False,True):
                        ix = np.flatnonzero(picks[1]==flag)
                        if not len(ix):
                            continue
                        j = ix[0]
                        stop = int(ns[j])
                        prefix = [dict(pairs_pct=pairs[ids[j,i]].tolist(),mismatches=0,
                                       triple=[k+1 for k in study.boot.TRIPLES[cols[j,i]]]) for i in range(n)]
                        data = dict(prefix=prefix,continuation_pct=x[j,n:stop].tolist())
                        out = method.calculate(data,len(f),t,stop,source,o)
                        self.assertEqual(out['chosen'],method.CONTROLS[0 if flag else 1])
                        self.assertEqual(out['previous_choice'],method.CONTROLS[0 if picks[0][j] else 1])
                        self.assertAlmostEqual(out['verification_pct'],(b if flag else r)[j]+med[j])
                        self.assertAlmostEqual(out['width_pp'],2*half[j])
                        self.assertAlmostEqual(out['score'],method.direction(features[j]))
                        self.assertEqual(out['union_boards'],max(n,stop))
                        self.assertEqual(out['records'],9*n+3*max(stop-n,0))


class Replay(unittest.TestCase):
    def test_history(self):
        rows = read('historical')
        self.assertEqual(rows,list(report.historical()))
        self.assertEqual(read('historical_gap'),list(report.historical_gap()))
        for g,n,seeds,strong,worse in [('remaining9',9,9,9,9),('new29',29,28,26,0)]:
            group = [r for r in rows if r['group']==g]
            self.assertEqual(len(group),n)
            self.assertEqual(sum(r['streams']==2 for r in group),seeds)
            self.assertEqual(sum(min(r['bias_increase_low'],r['mse_increase_low'])>0 for r in group),strong)
            self.assertEqual(sum(r['worse_than_blend'] for r in group),worse)
            for r in group:
                self.assertAlmostEqual(r['mse_change'],r['variance_change']+r['bias_squared_change'])
                self.assertAlmostEqual(r['selected_shift_pp']*r['blend_pct']/100,r['bias_pp']-r['previous_bias'])

    def test_pooled(self):
        for view,n,modes in [('complete',176,4),('deletion',1760,2),('holdout',8,2)]:
            data = read(view)
            self.assertEqual(len(data),n*modes*3)
            z = NormalDist().inv_cdf(1-.05/n)
            sets = {s:by_cell(data,s) for s in ('fresh','confirm','pooled')}
            for k,bank in sets['pooled'].items():
                for m,r in bank.items():
                    self.assertNotEqual(r['training'],r['panel'][:7])
                    self.assertEqual(r['invalid'],0)
                    for col in ('hits','trials','blend_count','won','lost','same_error','changed','tied','closer'):
                        self.assertEqual(r[col],sum(sets[s][k][m][col] for s in ('fresh','confirm')))
                    size = r['trials']
                    self.assertAlmostEqual(100*r['hits']/size,r['coverage_pct'])
                    self.assertEqual(r['simultaneous_low_pct']>=95,
                                     r['hits']-.95*size>=z*math.sqrt(.95*.05*size))
                    if r['stop']=='all':
                        self.assertEqual(size,1200000)
                    if r['target']==.5 and r['stop']==48:
                        self.assertEqual(size,180000)
                    if r['stop']=='early':
                        self.assertEqual(size,sum(sets['pooled'][(*k[:3],stop)][m]['trials']
                                                  for stop in (24,36)))
                    self.assertEqual(r['width_pp'],bank['switch']['width_pp'])
                    self.assertEqual(r['won']+r['lost']+r['same_error'],size)
                    self.assertGreaterEqual(r['changed'],r['won']+r['lost'])
                    self.assertEqual(r['blend_closer']+r['regularized_closer']+r['tied'],size)
                    self.assertAlmostEqual(r['accuracy_pct'],100*(r['closer']+.5*r['tied'])/size)
                    self.assertAlmostEqual(r['accuracy_pct']-bank['switch']['accuracy_pct'],
                                           100*(r['won']-r['lost'])/size)
                    self.assertAlmostEqual(r['mae_pp']-r['regret_pp'],
                                           bank['switch']['mae_pp']-bank['switch']['regret_pp'])
                    if m=='rank':
                        if view=='holdout':
                            # The original check failed in all four XMC2016 cells.
                            self.assertEqual(r['coverage_pct']>=95,r['panel'].startswith('XMC2015'))
                            self.assertEqual(r['changed'],0)
                        else:
                            self.assertGreaterEqual(r['coverage_pct'],95)
                        b = method.models()[r['training']][k[0]]['blend_transfer']
                        if abs(b[61]+.20)>.08:
                            self.assertEqual(r['blend_count'],0)
                            self.assertEqual(r['changed'],0)
        self.assertEqual(sum(r['retained'] for r in read('proposals')),1080000)

    def test_summary(self):
        checks = []
        for family,name in [('complete','summary'),('deletion','omissions'),('holdout','temporal')]:
            data = read(family)
            checks.extend(report.diagnosis(data,family))
            rows = read(name)
            self.assertEqual(rows,list(report.summary(data,family)))
            if family!='holdout':
                for group in ('total','remaining9','new29'):
                    pair = {r['method']:r for r in rows if r['sample']=='pooled' and r['group']==group
                            and r['omitted'] in ('none','any')}
                    a,b = (pair[m] for m in method.METHODS)
                    for col in ('abs_bias_pp','rmse_pp','regret_pp'):
                        self.assertLess(b[col],a[col])
                    self.assertGreater(b['accuracy_pct'],a['accuracy_pct'])
        self.assertEqual(read('diagnosis'),checks)
        for r in checks:
            for k,low,high in [('abs_gain_pp','gain_lower_pp','gain_upper_pp'),
                               ('accuracy_gain_pp','accuracy_lower_pp','accuracy_upper_pp'),
                               ('mae_gain_pp','mae_lower_pp','mae_upper_pp')]:
                self.assertLessEqual(r[low],r[k]+1e-15)
                self.assertGreaterEqual(r[high],r[k]-1e-15)

    def test_refits(self):
        self.assertEqual(read('sensitivity'),list(report.sensitivity(read('complete')+read('deletion'))))
        self.assertEqual(len(read('sensitivity')),44)
        for r in read('sensitivity'):
            self.assertIn(r['cells'],(52,60,64))
            for metric in ('bias','rmse'):
                self.assertAlmostEqual(r['gap_'+metric],abs(r['train_'+metric]-r['eval_'+metric]))
        for r in read('training'):
            self.assertNotEqual(r['panel'][8:],r['omitted'])
            self.assertNotEqual(r['panel'][8:],'block_01')
            self.assertEqual(r['panel'][:7],r['training'])

    def test_cost(self):
        bills = read('cost')
        self.assertEqual(len(bills),288*4)
        self.assertEqual(read('budget'),list(report.budgets()))
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method']!='fixed46':
                self.assertIn(dict(r,method='balanced'),bills)

class Protected(unittest.TestCase):
    def test_gate_limits(self):
        self.assertFalse(policy.moderate(.05))
        self.assertFalse(policy.moderate(.20))
        self.assertTrue(policy.moderate(.1))
        self.assertFalse(policy.abstain(11,24))
        self.assertTrue(policy.abstain(12,24))
        cells = read('support')
        self.assertEqual(len(cells),22)
        for r in cells:
            if not r['panel'].endswith('block_01'):
                self.assertFalse(policy.abstain(r['moderate_boards'],min(method.PREFIX.values())))
        if np is not None:
            self.assertEqual(cells,list(early.support()))

    @unittest.skipIf(np is None,'NumPy required')
    def test_fallback_live(self):
        for panel in method.PANELS:
            ids,cols = study.draw(panel,7749,150)
            source, = [q for q in method.PANELS if q!=panel]
            with np.load(study.boot.DATA/(panel.lower()+'.npz')) as df:
                a = df['counts'][:,df['windows'].tolist().index(study.HOLDOUT)].astype(float)
                pairs = 100*a/study.boot.metadata(panel)['bits']
            for t,ns,centers,h,enabled,_,f,_ in early.predictions(panel,ids,cols):
                n = method.PREFIX[t]
                j = np.flatnonzero(enabled)[0]
                stop = int(ns[j])
                prefix = [dict(pairs_pct=pairs[ids[j,i]].tolist(),mismatches=0,
                               triple=[k+1 for k in study.boot.TRIPLES[cols[j,i]]]) for i in range(n)]
                _,x,_,_ = study.assignments(panel,study.HOLDOUT,ids,cols)
                data = dict(prefix=prefix,continuation_pct=x[j,n:stop].tolist())
                r = policy.calculate(data,len(f),t,stop,source)
                self.assertTrue(r['fallback'])
                self.assertEqual(r['chosen'],'guard_shared')
                self.assertEqual((r['training'],r['omitted']),('both_panels','none'))
                omitted = policy.calculate(data,len(f),t,stop,source,'block_02')
                self.assertEqual(omitted['rank_omitted'],'block_02')
                self.assertEqual(omitted['omitted'],'none')
                self.assertEqual(omitted['verification_pct'],r['verification_pct'])
                self.assertAlmostEqual(r['verification_pct'],centers[-1,j])
                self.assertAlmostEqual(r['width_pp'],2*h[j])
                original = method.calculate(data,len(f),t,stop,source)
                for field in ('union_boards','records','stop'):
                    self.assertEqual(r[field],original[field])
                self.assertAlmostEqual(original['verification_pct'],centers[3,j])

    def test_coverage_after_abstention(self):
        rows = read('followup')
        self.assertEqual(len(rows),3*8*6)
        z = NormalDist().inv_cdf(1-.05/8)
        for sample in ('pooled','fresh','confirm'):
            bank = by_cell([dict(r,omitted='none') for r in rows],sample)
            self.assertEqual(len(bank),8)
            for block in bank.values():
                a,b = block['rank'],block['protected']
                self.assertEqual(a['equal_centers_pct'],100)
                self.assertLessEqual(b['peak'],48)
                self.assertEqual(b['invalid'],0)
                self.assertEqual(b['trials'],1200000 if sample=='pooled' else 600000)
                self.assertAlmostEqual(100*b['hits']/b['trials'],b['coverage_pct'])
                self.assertGreaterEqual(b['coverage_pct'],95)
                self.assertGreaterEqual(b['simultaneous_low_pct'],95)
                self.assertGreaterEqual(b['hits']-.95*b['trials'],z*math.sqrt(.95*.05*b['trials']))
                self.assertLess(abs(b['bias_pp']),abs(a['bias_pp']))
                self.assertLess(b['rmse_pp'],a['rmse_pp'])
                for field in ('width_pp','boards','records','trials'):
                    self.assertEqual(a[field],b[field])
                for m in ('regularized','blend_transfer','rank','switch'):
                    self.assertLessEqual(block[m]['coverage_pct'],b['oracle_coverage_pct'])
