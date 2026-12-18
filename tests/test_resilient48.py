"""Regression tests for the XMC paired comparison and source deletion replays."""
import copy
import json
import math
from pathlib import Path
from statistics import NormalDist
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import resilient48 as cli
import resilient48_method as method
import resilient48_report as report
from resilient48_report import read, key, PAIRS

try:
    import numpy as np
    import resilient48_audit as audit
    import resilient48_study as study
    import resilient48_fit as fit
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


class Development(unittest.TestCase):
    def test_focus(self):
        groups = report.groups()
        self.assertEqual(len(groups['transfer11']),11)
        self.assertEqual(len(groups['shared7']),7)
        self.assertTrue(groups['shared7'] <= groups['shared46'])
        self.assertFalse(groups['transfer11'] & groups['transfer28'])
        self.assertEqual({p for p,t,k in groups['transfer11']},
                         {'XMC2015_block_'+w for w in ('02','04','11')})
        data = read('historical')
        self.assertEqual(data,list(report.historical()))
        for r in data:
            self.assertAlmostEqual(r['mse_change'],r['bias_squared_change']+r['variance_change'])
            self.assertGreater(r['abs_increase_pp'],0)
            if r['group']=='transfer11':
                self.assertGreater(r['mse_lower'],0)
            else:
                self.assertLess(r['mse_change'],0)
        self.assertEqual(sum(r['increase_lower_pp']>0 for r in data if r['group']=='shared7'),2)

    def test_aggregates(self):
        rows = read('cancellation')
        self.assertEqual(rows,list(report.cancellation()))
        for k in ('all','early'):
            a = next(r for r in read('historical') if r['panel']=='XMC2015_block_08' and r['stop']==k)
            self.assertAlmostEqual(sum(r['weight'] for r in rows if r['aggregate']==k),1)
            self.assertAlmostEqual(sum(r['contribution_pp'] for r in rows if r['aggregate']==k),
                                   a['bias_pp']-a['previous_bias'])
        ab = read('ablation')
        self.assertEqual({key(r) for r in ab},report.groups()['total'])
        bank = {key(r):r for r in ab}
        for r in ab:
            self.assertLessEqual(abs(r['joint_bias']),max(.8*abs(r['paired_bias']),.000005)+1e-8)
            self.assertLessEqual(r['joint_rmse'],.995*r['paired_rmse']+1e-8)
            if r['stop']=='early':
                p,t,_ = key(r)
                self.assertEqual(r['trials'],bank[p,t,24]['trials']+bank[p,t,36]['trials'])
                self.assertEqual(bank[p,t,'all']['trials'],1200000)
            for label in ('historical','candidate'):
                self.assertAlmostEqual(r[label+'_shift'],sum(r[label+'_'+x]
                    for x in ('location','skew','tails','bounded')))

    @unittest.skipIf(np is None,'NumPy required')
    def test_source_only(self):
        rand = np.random.default_rng(2030)
        data = {}
        for r in read('ablation'):
            x = rand.normal(size=(40,97))
            x[:,1] = 1
            data[key(r)] = x.T@x
        for source in method.PANELS:
            for omit in audit.OMITS:
                keep = {k:v for k,v in data.items() if k[0][:7]==source and k[0][8:]!=omit}
                full = fit.source_cells(data,source,omit)
                sub = fit.source_cells(keep,source,omit)
                np.testing.assert_array_equal(full,sub)
                self.assertEqual(len(full),64 if omit=='none' else 60 if omit in audit.EXTRA else 52)
                for learn in (fit.transfer,fit.control):
                    np.testing.assert_allclose(learn(full),learn(sub))
        with self.assertRaises(ValueError):
            fit.source_cells({},'XMC2015','block_08')

    @unittest.skipIf(np is None,'NumPy required')
    def test_control_calibration(self):
        rows = read('calibration')
        self.assertEqual(len(rows),1760)
        params = copy.deepcopy(method.models())
        audit.radii(params,rows)
        self.assertEqual(params,method.models())
        for r in rows:
            self.assertNotEqual(r['panel'][8:],r['omitted'])
            self.assertEqual(r['panel'][:7],r['training'])
        with self.assertRaises(ValueError):
            audit.radii(params,rows[1:]+[rows[1]])

    def test_refit_comparison(self):
        data = read('sensitivity')
        self.assertEqual(len(data),66)
        older = {(r['training'],r['omitted']):r for r in report.prior.read('blend_sensitivity')}
        for r in data:
            for m in ('bias','rmse'):
                self.assertAlmostEqual(r['gap_'+m],abs(r['train_'+m]-r['eval_'+m]))
                if r['method']=='blend_transfer':
                    ref = older[r['training'],r['omitted']]
                    self.assertAlmostEqual(r['eval_'+m],ref['eval_'+m])


class Replay(unittest.TestCase):
    def test_original_controls(self):
        rows = read('original')
        self.assertEqual(len(rows),352)
        groups = report.groups()
        current = report.by_cell(read('complete'),'pooled')
        for r in rows:
            k,m = key(r),r['method']
            selected = 'transfer11' if m=='regularized' else 'shared7'
            self.assertEqual(r['focus'],int(k in groups[selected]))
            self.assertEqual(r['bias_better'],int(abs(r['bias_pp'])<abs(r['original_bias'])))
            self.assertEqual(r['rmse_better'],int(r['rmse_pp']<r['original_rmse']))
            for col in ('bias_pp','rmse_pp','trials'):
                self.assertEqual(r[col],current[('none',*k)][m][col])

    def test_rows(self):
        for view,n,methods in [('complete',176,4),('deletion',1760,2)]:
            data = read(view)
            self.assertEqual(len(data),n*methods*3)
            z = NormalDist().inv_cdf(1-.05/n)
            sets = {s:report.by_cell(data,s) for s in ('fresh','confirm','pooled')}
            for k,bank in sets['pooled'].items():
                self.assertEqual(len(bank),methods)
                for name,r in bank.items():
                    b = bank[next(pair[0] for pair in PAIRS if name in pair)]
                    self.assertEqual(r['invalid'],0)
                    for col in ('hits','trials','cross_hits'):
                        self.assertEqual(r[col],sum(sets[s][k][name][col] for s in ('fresh','confirm')))
                    size = r['trials']
                    self.assertAlmostEqual(100*r['hits']/size,r['coverage_pct'])
                    self.assertEqual(r['simultaneous_low_pct']>=95,
                                     r['hits']-.95*size>=z*math.sqrt(.95*.05*size))
                    self.assertAlmostEqual(r['bias_delta_pp'],r['bias_pp']-b['bias_pp'])
                    self.assertAlmostEqual(r['mse_delta'],r['rmse_pp']**2-b['rmse_pp']**2)
                    if r['stop']=='all':
                        self.assertEqual(size,1200000)
                    if r['target']==.5 and r['stop']==48:
                        self.assertEqual(size,180000)
                    if name=='joint_shared':
                        self.assertEqual(r['width_pp'],b['width_pp'])
                        self.assertEqual(r['cross_hits'],r['hits'])
        self.assertEqual(sum(r['retained'] for r in read('proposals')),1080000)

    def test_summary(self):
        for source,summary,n in [('complete','summary',176),('deletion','omissions',1760)]:
            data = read(source)
            rows = read(summary)
            self.assertEqual(rows,list(report.summary(data,source=='deletion')))
            if source=='complete':
                self.assertEqual(read('diagnosis'),list(report.diagnosis(data,report.groups())))
            total = {r['method']:r for r in rows if r['sample']=='pooled' and r['group']=='total'
                     and r['omitted'] in ('none','any')}
            for a,b in (PAIRS if source=='complete' else PAIRS[:1]):
                self.assertEqual(total[b]['observed95'],n)
                self.assertEqual(total[b]['simultaneous95'],n)
                self.assertLessEqual(total[b]['width_pp'],total[a]['width_pp'])
                for metric in ('abs_bias_pp','rmse_pp'):
                    self.assertLess(total[b][metric],total[a][metric])
        with self.assertRaises(ValueError):
            list(report.summary(data[:-1],True))

    def test_cost(self):
        bills = read('cost')
        self.assertEqual(len(bills),288*6)
        self.assertEqual(read('budget'),list(report.budgets()))
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method']!='fixed46':
                self.assertIn(dict(r,method='balanced'),bills)

    @unittest.skipIf(np is None,'NumPy required')
    def test_live(self):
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
                bank = study.errors(p,w,f,ids,x,v,t,ns)
                self.assertEqual(study.FAMILIES,PAIRS)
                stop = int(ns[0])
                prefix = [dict(pairs_pct=pairs[ids[0,j]].tolist(),mismatches=0,
                               triple=[i+1 for i in study.boot.TRIPLES[cols[0,j]]]) for j in range(n)]
                data = dict(prefix=prefix,continuation_pct=x[0,n:stop].tolist())
                for i,src,omit in [(0,source,'none'),(1,source,study.OMITS[1]),(-1,None,'none')]:
                    r = method.calculate(data,len(f),t,stop,src,omit)
                    self.assertAlmostEqual(r['verification_pct'],bank[i,1,0,0]+f.mean())
                    self.assertAlmostEqual(r['width_pp'],2*bank[i,1,1,0])
                    self.assertEqual(r['union_boards'],max(n,stop))
                    self.assertEqual(r['records'],9*n+3*max(stop-n,0))

    def test_cli(self):
        def call(*args):
            return subprocess.run([sys.executable,'-BS','src/resilient48.py','--format','json',*args],
                                  capture_output=True,cwd=ROOT,text=True)
        args = ['--input','examples/center48.json','--total','143','--target-rmse','.5','--stop','24']
        self.assertEqual(call(*args,'--omit','block_02').returncode,2)
        self.assertEqual(json.loads(call(*args).stdout)[0]['method'],'joint_shared')
        r, = json.loads(call(*args,'--source','XMC2015','--omit','block_02').stdout)
        self.assertEqual((r['method'],r['omitted']),('regularized','block_02'))
        self.assertEqual(call('--schedule','--source','XMC2016').returncode,2)
        self.assertEqual(len(json.loads(call('--view','historical','--group','shared7').stdout)),7)
        results = json.loads(call('--view','omissions','--source','XMC2015','--omit','any').stdout)
        self.assertEqual([(r['group'],r['cells']) for r in results],[('XMC2016',880)]*2)
        self.assertEqual(len(json.loads(call('--view','deletion','--source','XMC2016',
                                             '--group','transfer11','--method','regularized').stdout)),110)
