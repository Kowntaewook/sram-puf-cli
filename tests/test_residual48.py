"""Matched XMC allocations, reproducibility and external hardware checks."""
from collections import defaultdict
import json
import math
from pathlib import Path
from statistics import fmean, stdev, NormalDist
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import residual48_method as rule
import residual48_refine as follow
import residual48_report as report
from residual48_report import read, by_cell

try:
    import numpy as np
    import residual48_study as study
    import residual48_external as ext
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


class Methods(unittest.TestCase):
    def test_cli(self):
        def run(*args):
            return subprocess.run([sys.executable,'-BS','src/residual48.py','--format','json',*args],
                                  capture_output=True,cwd=ROOT,text=True)
        args = ['--input','examples/center48.json','--total','143','--target-rmse','.5','--stop','24']
        self.assertEqual(run(*args).returncode,2)
        self.assertEqual(run(*args,'--scope','xmc').returncode,2)
        self.assertEqual(run(*args,'--scope','external','--source','XMC2015').returncode,2)
        self.assertEqual(run(*args,'--scope','external','--total','50').returncode,2)
        out, = json.loads(run(*args,'--scope','external').stdout)
        y = [fmean(r['pairs_pct']) for r in json.loads((ROOT/'examples/center48.json').read_text())['prefix']]
        self.assertAlmostEqual(out['verification_pct'],fmean(y))
        self.assertAlmostEqual(out['width_pp'],2*2.58*stdev(y)*math.sqrt(1/24-1/143))
        out, = json.loads(run(*args,'--scope','xmc','--source','XMC2015').stdout)
        self.assertLessEqual(abs(out['adjustment_pp']),out['width_pp']/8)
        ref, = json.loads(run(*args,'--scope','xmc','--source','XMC2015','--refined').stdout)
        self.assertAlmostEqual(out['width_pp'],ref['width_pp'])
        self.assertEqual(ref['method'],'refined')
        self.assertEqual(run(*args,'--scope','external','--refined').returncode,2)
        self.assertEqual(run('--view','external','--refined').returncode,2)
        self.assertEqual(json.loads(run('--refined','--group','total').stdout),
                         [r for r in read('summary',True) if r['group']=='total' and r['sample']=='pooled'])
        self.assertEqual(len(json.loads(run('--view','diagnosis','--group','loss4').stdout)),4)
        self.assertEqual(len(json.loads(run('--view','external','--method','protected').stdout)),16)

    @unittest.skipIf(np is None,'NumPy required')
    def test_matched_paths(self):
        study.verify()
        for p in rule.PANELS:
            source, = [q for q in rule.PANELS if q!=p]
            for w in ('block_01','block_02','block_04'):
                with np.load(study.boot.DATA/(p.lower()+'.npz')) as df:
                    counts = df['counts'][:,df['windows'].tolist().index(w)].astype(float)
                pairs = 100*counts/study.boot.metadata(p)['bits']
                panel = ext.prepare(pairs)
                ids,cols = study.draw(p,81236,180)
                f,x,v,stops = study.assignments(p,w,ids,cols)
                scores = dict(study.scores(p,w,f,ids,x,v,stops))
                refined = dict(study.scores(p,w,f,ids,x,v,stops,refined=True))
                for t,ns in stops.items():
                    bank,gate,check = ext.predict(panel,ids,cols,t)
                    np.testing.assert_array_equal(ns,check)
                    n = rule.PREFIX[t]
                    j = int(np.argmax(gate))
                    stop = int(ns[j])
                    prefix = [dict(pairs_pct=pairs[ids[j,i]].tolist(),mismatches=0,
                                   triple=[k+1 for k in study.boot.TRIPLES[cols[j,i]]]) for i in range(n)]
                    data = dict(prefix=prefix,continuation_pct=x[j,n:stop].tolist())
                    for method in rule.METHODS:
                        row = scores[p+'_'+w,t,'all',method,'none',source]
                        centers,h = bank[source,method]
                        err = centers-f.mean()
                        self.assertAlmostEqual(row[1],err.sum())
                        self.assertAlmostEqual(row[2],err@err)
                        self.assertEqual(row[4],(abs(err)<=h).sum())
                    a = rule.calculate(data,len(f),t,stop,source)
                    self.assertEqual(a['fallback'],w=='block_01')
                    c = follow.calculate(data,len(f),t,stop,source)
                    self.assertLessEqual(abs(c['adjustment_pp']),c['width_pp']/8+1e-14)
                    self.assertAlmostEqual(c['width_pp'],a['width_pp'])
                    key = p+'_'+w,t,'all','residual','none',source
                    single = dict(study.scores(p,w,f,ids[j:j+1],x[j:j+1],v,{t:ns[j:j+1]},refined=True))
                    self.assertAlmostEqual(single[key][1],c['verification_pct']-f.mean())
                    self.assertEqual(scores[key][3],refined[key][3])
                    if a['fallback']:
                        self.assertEqual(c['adjustment_pp'],0)
                        self.assertEqual(a['adjustment_pp'],0)
                    b = rule.calculate(data,len(f),t,stop,scope='external')
                    for out,ref in [(a,bank[source,'residual']),(b,bank['none','external_mean'])]:
                        self.assertAlmostEqual(out['verification_pct'],ref[0][j])
                        self.assertAlmostEqual(out['width_pp'],2*ref[1][j])
                        self.assertEqual(out['records'],9*n+3*max(0,stop-n))
                        self.assertEqual(out['union_boards'],max(n,stop))

    @unittest.skipIf(np is None,'NumPy required')
    def test_bit_counts_and_draw(self):
        a = np.zeros((9,262144),np.uint16)
        a[0,:] = 65535
        out = ext.differences(a)
        np.testing.assert_array_equal(out[:8],100.)
        np.testing.assert_array_equal(out[8:],0.)
        ids,cols = ext.draw(345,77,150)
        self.assertTrue((np.diff(np.sort(ids,axis=1),axis=1)>0).all())
        np.testing.assert_array_equal(cols,np.tile(cols[:,:12],(1,4)))
        for batch in cols[:10]:
            self.assertEqual(len({j for i in batch for j in study.boot.TRIPLES[i]}),9)
            self.assertEqual(len({j for i in batch for j in study.boot.TRIPLE_PAIRS[i]}),36)



class Replay(unittest.TestCase):
    def test_history(self):
        rows = read('historical')
        self.assertEqual(rows,list(report.historical()))
        self.assertEqual(len(rows),4)
        self.assertEqual(sum(r['deletions_worse'] for r in rows),40)
        for r in rows:
            self.assertEqual(r['panel'],'XMC2015_block_02')
            self.assertGreater(r['bias_pp'],r['previous_bias'])
            self.assertGreater(r['rmse_pp'],r['previous_rmse'])
            self.assertAlmostEqual(r['variance_change']+r['bias_squared_change'],r['mse_change'])
        gap = read('historical_gap')
        self.assertEqual(gap,list(report.historical_gap()))
        parts = defaultdict(list)
        for r in gap:
            parts[r['training'],r['omitted']].append(r)
        self.assertEqual(len(parts),20)
        for group in parts.values():
            self.assertAlmostEqual(sum(r['contribution_pp'] for r in group),group[0]['gap_change'])

    def test_xmc(self):
        for refined in [False,True]:
            with self.subTest(refined=refined):
                self.xmc(refined)

    def xmc(self,refined):
        def rows_for(name):
            return read(name,refined)
        checks = []
        for family,name,n in [('complete','summary',176),('deletion','omissions',1760),('holdout','temporal',8)]:
            rows = rows_for(family)
            self.assertEqual(len(rows),3*2*n)
            checks.extend(report.diagnosis(rows,family))
            self.assertEqual(rows_for(name),list(report.summary(rows,family)))
            streams = [by_cell(rows,s) for s in ('fresh','confirm','pooled')]
            for k,bank in streams[-1].items():
                a,b = [bank[m] for m in rule.METHODS]
                self.assertEqual(a['width_pp'],b['width_pp'])
                self.assertEqual(a['trials'],b['trials'])
                self.assertGreaterEqual(b['coverage_pct'],95)
                for m,r in bank.items():
                    self.assertNotEqual(r['training'],r['panel'][:7])
                    for col in ('hits','trials','invalid'):
                        self.assertEqual(r[col],sum(v[k][m][col] for v in streams[:2]))
                    self.assertEqual(r['invalid'],0)
                    self.assertAlmostEqual(100*r['hits']/r['trials'],r['coverage_pct'])
                    if r['target']==.5 and r['stop']==48:
                        self.assertEqual(r['trials'],180000)
                    if r['stop']=='all':
                        self.assertEqual(r['trials'],1200000)
                    z = NormalDist().inv_cdf(1-.05/n)
                    self.assertEqual(r['simultaneous_low_pct']>=95,
                                     r['hits']-.95*r['trials']>=z*math.sqrt(.95*.05*r['trials']))
        self.assertEqual(checks,rows_for('diagnosis'))
        for name in ('summary','omissions'):
            for group in ('total','loss4'):
                a,b = [r for r in rows_for(name) if r['sample']=='pooled' and r['group']==group
                       and r['omitted'] in ('none','any')]
                self.assertEqual((a['method'],b['method']),rule.METHODS)
                if group=='loss4':
                    self.assertEqual(b['both'],b['cells'])
                for col in ('abs_bias_pp','rmse_pp'):
                    self.assertLess(b[col],a[col])

    def test_sources_and_budgets(self):
        for refined in [False,True]:
            with self.subTest(refined=refined):
                self.sources(refined)

    def sources(self,refined):
        def rows_for(name):
            return read(name,refined)
        self.assertEqual(rows_for('sensitivity'),list(report.sensitivity(rows_for('complete')+rows_for('deletion'),refined)))
        for r in rows_for('training'):
            self.assertEqual(r['panel'][:7],r['training'])
            self.assertNotEqual(r['panel'][8:],r['omitted'])
        self.assertEqual(rows_for('budget'),list(report.budgets(refined)))
        costs = rows_for('cost')
        self.assertEqual(len(costs),288*4)
        for r in costs:
            self.assertLessEqual(r['peak'],48)
            if r['method']!='fixed46':
                self.assertIn(dict(r,method='balanced'),costs)
        self.assertEqual(sum(r['retained'] for r in rows_for('proposals')),1080000)

    def test_gaps(self):
        for p in rule.PANELS:
            data = [r for r in read('sensitivity',True) if r['training']==p and r['omitted']!='none']
            for metric in ('gap_bias','gap_rmse','eval_bias','eval_rmse'):
                a,b = [fmean(r[metric] for r in data if r['method']==m) for m in rule.METHODS]
                self.assertLess(b,a)

    def test_external(self):
        audit = read('audit')
        self.assertEqual(len({r['maker'] for r in audit}),5)
        self.assertEqual(len({(r['maker'],r['part']) for r in audit}),23)
        self.assertEqual(sum(r['devices'] for r in audit),345)
        for name,total,windows in [('external',345,2),('stress',50,1)]:
            groups = defaultdict(dict)
            for r in read(name):
                self.assertEqual(r['total'],total)
                self.assertEqual(r['trials'],sum(r['stopped'+str(i)] for i in (24,36,48)))
                self.assertLessEqual(r['peak'],48)
                self.assertEqual(r['invalid'],0)
                self.assertAlmostEqual(r['coverage_pct'],100*r['hits']/r['trials'])
                n = rule.PREFIX[r['target']]
                self.assertAlmostEqual(r['boards'],sum(max(n,i)*r['stopped'+str(i)]
                                       for i in (24,36,48))/r['trials'])
                self.assertAlmostEqual(r['records'],9*n+3*(r['boards']-n))
                groups[r['panel'],r['target'],r['sample']][r['training'],r['method']] = r
            self.assertEqual(len(groups),windows*4*3)
            for (p,t,s),block in groups.items():
                self.assertEqual(len(block),9)
                a = block['XMC2015','protected']
                b = block['none','mean_same_width']
                c = block['none','external_mean']
                for field in ('boards','records','gate_count','reference_pct'):
                    self.assertEqual(len({r[field] for r in block.values()}),1)
                self.assertEqual(a['width_pp'],b['width_pp'])
                for field in ('bias_pp','rmse_pp'):
                    self.assertEqual(b[field],c[field])
                    self.assertLess(abs(c[field]),abs(a[field]))
                self.assertLess(a['coverage_pct'],95)
                self.assertGreaterEqual(c['simultaneous_low_pct'],95)
                if name=='external':
                    self.assertLess(b['coverage_pct'],95)
                if s=='pooled':
                    for k,r in block.items():
                        for field in ('hits','trials','gate_count'):
                            self.assertEqual(r[field],sum(groups[p,t,j][k][field] for j in ('fresh','confirm')))

    def test_stops(self):
        bank = defaultdict(dict)
        for r in read('stops'):
            self.assertEqual(r['coverage_pct']=='NA',r['trials']==0)
            if r['trials']:
                self.assertAlmostEqual(r['coverage_pct'],100*r['hits']/r['trials'])
            bank[r['panel'],r['target'],r['training'],r['method']][r['stop']] = r
        self.assertEqual(len(bank),16)
        for r in read('external'):
            k = (r['panel'],r['target'],r['training'],r['method'])
            if r['sample']=='pooled' and k in bank:
                parts = bank.pop(k)
                self.assertEqual(set(parts),{24,36,48})
                for stop,part in parts.items():
                    self.assertEqual(part['trials'],r['stopped'+str(stop)])
                self.assertEqual(sum(p['hits'] for p in parts.values()),r['hits'])
                for col,power in [('bias_pp',1),('rmse_pp',2),('width_pp',1)]:
                    total = sum(p['trials']*p[col]**power for p in parts.values() if p['trials'])
                    self.assertAlmostEqual(total/r['trials'],r[col]**power)
        self.assertFalse(bank)


if __name__=='__main__':
    unittest.main()
