"""Regression tests for the XMC switch and its paired holdouts."""
import json
import math
from pathlib import Path
from statistics import NormalDist
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import switch48_method as method
import switch48_report as report
from switch48_report import read, key, by_cell

try:
    import numpy as np
    import switch48_study as study
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


class Decisions(unittest.TestCase):
    def test_safeguards(self):
        for sign in (-1,1):
            self.assertTrue(method.choose(sign*.01,sign*.31,.05,-.20))
            self.assertFalse(method.choose(sign*.01,sign*.30,.05,-.20))
            self.assertFalse(method.choose(sign*.01,-sign*.31,.05,-.20))
            self.assertFalse(method.choose(sign*.011,sign*.31,.05,-.20))
            self.assertFalse(method.choose(sign*.01,sign*.31,.05,-.29))
        self.assertFalse(method.choose(0,1.,.2,-.20))

    def test_cli(self):
        def call(*args):
            return subprocess.run([sys.executable,'-BS','src/switch48.py','--format','json',*args],
                                  capture_output=True,cwd=ROOT,text=True)
        args = ['--input','examples/center48.json','--total','143','--target-rmse','.5','--stop','24']
        self.assertEqual(call(*args).returncode,2)
        self.assertEqual(call(*args,'--source','XMC2015','--omit','any').returncode,2)
        self.assertEqual(call('--schedule','--source','XMC2016').returncode,2)
        r, = json.loads(call(*args,'--source','XMC2015','--omit','block_02').stdout)
        self.assertEqual((r['method'],r['omitted'],r['union_boards']),('switch','block_02',24))
        rows = json.loads(call('--view','omissions','--source','XMC2015','--omit','any').stdout)
        self.assertEqual([(r['group'],r['cells']) for r in rows],[('XMC2016',880)]*5)
        rows = json.loads(call('--view','diagnosis','--group','loss56','--reference','regularized').stdout)
        self.assertEqual(len(rows),56)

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
                med,features = study.profiles(p,w,f,ids,x,v,t,ns)
                scores = dict(study.scores(p,w,f,ids,x,v,t,ns))
                for o,centers,choices,old_half,half in study.decisions(features,t,source):
                    delta = centers[0]-centers[1]
                    score = method.direction(features.T)
                    plain = ((delta*score)>0)&(np.abs(score)>.30)
                    np.testing.assert_array_equal(choices[3],plain)
                    neutral = features.copy()
                    neutral[:,61] = .4
                    skew = method.models()[source][o]['blend_transfer'][61]
                    expected = method.choose(delta,method.direction(neutral.T),half,skew)
                    np.testing.assert_array_equal(choices[4],expected)
                    for i,m in enumerate(method.CONTROLS):
                        stats = scores[p+'_'+w,t,'all',m,o,source]
                        diff = centers[2]-centers[i]
                        sq = diff*(2*(med-f.mean())+centers[2]+centers[i])
                        self.assertAlmostEqual(stats[-2],diff@diff)
                        self.assertAlmostEqual(stats[-1],sq@sq)
                    if o not in ('none','block_02'):
                        continue
                    for flag in (False,True):
                        ix = np.flatnonzero(choices[2]==flag)
                        if not len(ix):
                            self.assertEqual((o,source,flag),('block_02','XMC2015',True))
                            continue
                        j = ix[0]
                        stop = int(ns[j])
                        prefix = [dict(pairs_pct=pairs[ids[j,i]].tolist(),mismatches=0,
                                       triple=[k+1 for k in study.boot.TRIPLES[cols[j,i]]]) for i in range(n)]
                        data = dict(prefix=prefix,continuation_pct=x[j,n:stop].tolist())
                        r = method.calculate(data,len(f),t,stop,source,o)
                        self.assertEqual(r['chosen'],method.CONTROLS[0 if flag else 1])
                        self.assertAlmostEqual(r['verification_pct'],centers[2][j]+med[j])
                        self.assertAlmostEqual(r['width_pp'],2*half[j])
                        self.assertAlmostEqual(r['score'],method.direction(features[j]))
                        self.assertEqual(r['union_boards'],max(n,stop))
                        self.assertEqual(r['records'],9*n+3*max(stop-n,0))


class Replay(unittest.TestCase):
    def test_history(self):
        rows = read('historical')
        self.assertEqual(rows,list(report.historical()))
        self.assertEqual(len(rows),56)
        self.assertEqual(sum(r['variance_change']<0 for r in rows),13)
        self.assertEqual(sum(r['streams']==2 for r in rows),55)
        self.assertEqual(sum(min(r['bias_increase_low'],r['mse_increase_low'])>0 for r in rows),54)
        for r in rows:
            self.assertAlmostEqual(r['mse_change'],r['variance_change']+r['bias_squared_change'])
            self.assertAlmostEqual(r['shift'],sum(r[k] for k in ('location','skew','tails','bounded')))
            self.assertGreater(abs(r['bias_pp']),abs(r['previous_bias']))
            self.assertGreater(r['rmse_pp'],r['previous_rmse'])

    def test_pooled(self):
        for view,n in [('complete',176),('deletion',1760)]:
            data = read(view)
            self.assertEqual(len(data),n*5*3)
            z = NormalDist().inv_cdf(1-.05/n)
            sets = {s:by_cell(data,s) for s in ('fresh','confirm','pooled')}
            for k,bank in sets['pooled'].items():
                for m,r in bank.items():
                    self.assertNotEqual(r['training'],r['panel'][:7])
                    self.assertEqual(r['invalid'],0)
                    for col in ('hits','trials','blend_count','cross_hits'):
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
                    if m!='blend_transfer':
                        self.assertEqual(r['width_pp'],bank['regularized']['width_pp'])
                        self.assertEqual(r['hits'],r['cross_hits'])
                    if m=='switch':
                        self.assertGreaterEqual(r['coverage_pct'],95)
                        b = method.models()[r['training']][k[0]]['blend_transfer']
                        if abs(b[61]+.20)>.08:
                            self.assertEqual(r['blend_count'],0)
                            for col in ('bias_pp','rmse_pp','hits'):
                                self.assertEqual(r[col],bank['regularized'][col])
        self.assertEqual(sum(r['retained'] for r in read('proposals')),1080000)

    def test_summary(self):
        data = read('complete')
        drop = read('deletion')
        self.assertEqual(read('diagnosis'),list(report.diagnosis(data)))
        self.assertEqual(read('sensitivity'),list(report.sensitivity(data+drop)))
        self.assertEqual(len(read('sensitivity')),66)
        for r in read('sensitivity'):
            for metric in ('bias','rmse'):
                self.assertAlmostEqual(r['gap_'+metric],abs(r['train_'+metric]-r['eval_'+metric]))
        for r in read('training'):
            self.assertNotEqual(r['panel'][8:],r['omitted'])
            self.assertEqual(r['panel'][:7],r['training'])
        for view,rows in [('summary',data),('omissions',drop)]:
            results = read(view)
            self.assertEqual(results,list(report.summary(rows,view=='omissions')))
            for group in ('total','loss56'):
                total = {r['method']:r for r in results if r['sample']=='pooled' and r['group']==group
                         and r['omitted'] in ('none','any')}
                for col in ('abs_bias_pp','rmse_pp'):
                    self.assertLess(total['switch'][col],total['regularized'][col])
                self.assertEqual(total['switch']['width_pp'],total['regularized']['width_pp'])
                self.assertEqual(total['switch']['observed95'],total['switch']['cells'])

    def test_cost(self):
        bills = read('cost')
        self.assertEqual(len(bills),288*5)
        self.assertEqual(read('budget'),list(report.budgets()))
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method']!='fixed46':
                self.assertIn(dict(r,method='balanced'),bills)
