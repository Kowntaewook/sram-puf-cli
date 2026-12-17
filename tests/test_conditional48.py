"""Check conditional sampling, endpoint calibration, legacy points and paired cost accounting."""
import json
import math
from pathlib import Path
from statistics import fmean
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

import budget48
import conditional48 as cli
import conditional48_method as rule
import interval_method as ci
import residual

try:
    import numpy as np
    import conditional48_study as study
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


def run(*args,data=None,ok=True):
    result = subprocess.run([sys.executable,'-BS',str(ROOT/'src/conditional48.py'),'--format','json',*args],
                            input=json.dumps(data),text=True,capture_output=True)
    if result.returncode!=(0 if ok else 2):
        raise AssertionError(result.stderr or result.stdout)
    return json.loads(result.stdout) if ok else result.stderr


def key(r):
    return r['panel'],r['target'],r['stop'],r.get('method')


class Conditional(unittest.TestCase):
    def test_selected_anchors_and_offset(self):
        rows = rule.read('choices')
        self.assertEqual(len(rule.calibration()),18)
        for k,r in rule.calibration().items():
            options = [v for v in rows if key(v)[:3]==k]
            self.assertEqual(r,min(options,key=lambda a:(a['width_pp'],a['trim'])))
            x = list(range(r['stop']))
            a,b = rule.limits(x,r)
            self.assertAlmostEqual(b-a,r['cal_width_pp'])
            self.assertAlmostEqual(a+2,rule.limits([u+2 for u in x],r)[0])
            self.assertAlmostEqual(a,fmean(x)-r['right_error'])
        self.assertAlmostEqual(rule.anchor([0,0,0,1,2,12,40,99],3),1.5)

    def test_input_and_early_path(self):
        order = list(range(1,10))
        x = json.loads((ROOT/'examples/residual_scores.json').read_text())
        opts = ['--chip','XMC2016','--target-rmse','.4','--order',*map(str,order),'--scores','-']
        local,new = run(*opts,data=x)
        self.assertEqual(local['estimate_pct'],new['estimate_pct'])
        self.assertAlmostEqual(new['estimate_pct'],residual.individual(x,order,.4)['estimate_pct'])
        self.assertFalse(new['contains_point'])
        for bad in (x+[0]*12,[False]+x[1:],x[:-1],[-1]+x[1:],[101]+x[1:]):
            run(*opts,data=bad,ok=False)
        x = [1,15]*24
        before,after = run(*opts,data=x)
        self.assertEqual((before['lower_pct'],before['upper_pct']),(after['lower_pct'],after['upper_pct']))

    def test_pair_input(self):
        values = [3,4,5,3,4,5,4,6]
        a,b = run('--pairs','-',data=values)
        prev = budget48.calculate(values,8,2,143,'t')
        self.assertEqual(a['lower_pct'],prev['lower_pct'])
        self.assertEqual(a['estimate_pct'],b['estimate_pct'])
        self.assertAlmostEqual(b['width_pp'],rule.calibration()['XMC2016','pairs',8]['cal_width_pp'])
        for bad in ([0]*8,values[:7],[math.nan]+values[1:],values+[1]):
            run('--pairs','-',data=bad,ok=False)

    def test_calendar_input(self):
        args = ['--chip','STM32','--target-rmse','.2','--order',*map(str,range(1,10)),'--calendar','-']
        x = dict(prefix=[3,4]*12,remaining=[2,5]*12,early_pairs=[3]*8)
        r, = run(*args,data=x)
        self.assertEqual(r['method'],'impute')
        for bad in (dict(x,early_pairs=[1]*7),dict(x,prefix=[2,10]*12),
                    dict(x,remaining=[False]*24),dict(x,remaining=[]),dict(x,remaining=[1]*23+[101])):
            run(*args,data=bad,ok=False)

    def test_diagnoses(self):
        cells = {r['event']:r for r in rule.read('tail')}
        self.assertEqual(cells['all']['misses'],95966)
        self.assertEqual(cells['no_pair_gt8']['misses'],95956)
        for field in ('trials','misses','hits'):
            self.assertEqual(cells['all'][field],sum(cells[k][field] for k in
                                                     ('neither','board_only','pair_only','both')))
        old = [r for r in budget48.read('sensitivity') if r['sample']=='pooled' and
               r['stop']=='early' and not r['near']]
        causes = [r for r in rule.read('causes') if r['stop']=='early']
        self.assertEqual({(r['panel'],r['target']) for r in old},set(rule.FOCUS))
        for r in causes:
            self.assertAlmostEqual(r['front_pp']+r['rest_pp']+r['position_pp'],r['bias_pp'])
            ref, = [v for v in old if key(v)[:3]==key(r)[:3]]
            self.assertEqual((r['trials'],r['hits']),(ref['trials'],ref['hits']))

    def test_paired_results_and_budget(self):
        for prefix in ('','rare_'):
            lookup = {(r['sample'],*key(r)):r for r in rule.read(prefix+'coverage')}
            costs = {(r['sample'],*key(r)):r for r in rule.read(prefix+'cost')}
            self.assertEqual(set(lookup),set(costs))
            for k,row in lookup.items():
                s,p,t,n,m = k
                base = lookup[s,p,t,n,'sensitivity']
                self.assertEqual(row['hits']-base['hits'],row['gained']-row['lost'])
                self.assertEqual(row['near'],ci.coverage(row['hits'],row['trials'])['near'])
                price = costs[k]
                self.assertLessEqual(price['peak'],48)
                self.assertAlmostEqual(price['cost']-price['before_cost'],price['added'])
                if m=='conditional':
                    if (p,t) in rule.FOCUS:
                        prev = lookup[s,p,t,n,'directional']
                        self.assertEqual(price['added'],0)
                        for field in ('rmse_pp','bias_pp','exceed_pct'):
                            self.assertEqual(row[field],prev[field])
                        if n==48:
                            self.assertEqual(row['hits'],prev['hits'])
                    else:
                        self.assertEqual((row['gained'],row['lost']),(0,0))
                        self.assertEqual(price['added'],costs[s,p,t,n,'sensitivity']['added'])
                if m=='impute':
                    self.assertEqual(price['added'],0)
                if s=='pooled':
                    for field in ('trials','hits','gained','lost'):
                        self.assertEqual(row[field],sum(lookup.get((part,p,t,n,m),{}).get(field,0)
                                                        for part in ('fresh','confirm')))

    def test_rare_kept_separate(self):
        focus = run()
        self.assertEqual(len(focus),5)
        self.assertTrue(all(r['near'] for r in focus))
        self.assertTrue(all(r['near'] for r in run('--method','impute')))
        self.assertTrue(all(not r['near'] for r in run('--method','history')))
        pairs = {r['method']:r for r in run('--view','pairs')}
        self.assertEqual((pairs['pair_t']['near'],pairs['pair_rank']['near'],pairs['pair_history']['near']),(0,1,0))
        rare, = [r for r in focus if r['source']=='rare']
        self.assertEqual((rare['panel'],rare['target'],rare['trials']),('STM32',.2,238957))
        self.assertFalse(any(r['stop']=='all' for r in rule.read('rare_coverage')))
        general, = run('--view','early','--chip','STM32','--target-rmse','.2','--method','conditional')
        self.assertLess(general['trials'],1000)
        self.assertEqual(len(run('--view','coverage','--method','conditional')),28)

    def test_precise_check_is_separate(self):
        data = rule.read('precision')
        rows = run('--view','precision','--target-rmse','.2','--stop','36')
        self.assertEqual(len(rows),2)
        for r in rows:
            self.assertEqual(r['sample'],'additional')
            self.assertEqual(r['near'],ci.coverage(r['hits'],r['trials'])['near'])
            parts = [q for q in data if q['sample'] in ('extra1','extra2') and key(r)==key(q)]
            self.assertEqual(sum(q['trials'] for q in parts),r['trials'])
            self.assertEqual(sum(q['hits'] for q in parts),r['hits'])

@unittest.skipUnless(np is not None,'Only simulation needs NumPy.')
class Simulation(unittest.TestCase):
    def test_source_has_separate_data(self):
        study.verify()
        with patch.object(study.b,'draw',side_effect=AssertionError('held-out score read')):
            x,ns = study.fit.assignments('XMC2015',7265,80)
        self.assertEqual(x.shape,(80,48))
        self.assertEqual(set(ns),{.2,.3,.4})

    def test_calibration_matches_scalar(self):
        rng = np.random.default_rng(41)
        for n in (8,24,36):
            x = rng.uniform(size=(20,n))*9
            for r in rule.calibration().values():
                if r['stop']==n:
                    expected = [rule.limits(row.tolist(),r) for row in x]
                    np.testing.assert_allclose(study.signed(x,3,r).T+3,expected,atol=1e-13)
        self.assertEqual(study.fit.quantiles(np.arange(99)),(1,97))

    def test_calendar_equivalence_and_unavailable_dates(self):
        p = 'STM32'
        boards,cols = study.b.draw(p,738,128)
        x = study.fit.values(p)[boards,cols]
        n = study.b.stopping(p,boards,cols)[.3]
        self.assertEqual(set(n),{24,36,48})
        result = study.calendar(x,boards,cols,n,0)
        hidden = ((study.b.TRIPLE_MASK[cols]&256)>0)&(np.arange(48)>=n[:,None])
        altered = x.copy()
        altered[hidden] = 99
        other = study.calendar(altered,boards,cols,n,0)
        np.testing.assert_array_equal(result['impute'],other['impute'])
        self.assertTrue(np.any(result['complete']!=other['complete']))
        order = study.b.rng(p,738,1).permuted(np.broadcast_to(np.arange(9,dtype=np.int16),(128,9)),axis=1)
        for i,k in enumerate(n):
            prefix = x[i,:k].tolist()
            labels = (order[i]+1).tolist()
            before,after = [],[]
            for j,(slot,c) in enumerate(zip(boards[i],cols[i])):
                triple = study.boot.TRIPLES[c]
                if 8 in triple:
                    ij = study.boot.PAIRS.index(triple[:2])
                    v = float(study.fit.pairs(p)[slot,ij])
                    if j<k and k<48:
                        before.append(v)
                else:
                    v = float(x[i,j])
                if j>=k:
                    after.append(v)
            obs = rule.calendar(prefix,labels,after,before)
            np.testing.assert_allclose(result['impute'][:,i],obs)
            if i<12:
                row, = cli.stopped(p,.3,labels,prefix,dict(prefix=prefix,remaining=after,early_pairs=before))
                self.assertAlmostEqual(row['lower_pct'],obs[1])

    def test_original_points(self):
        panel = 'XMC2016'
        boards,cols = study.b.draw(panel,782,40)
        order = study.b.rng(panel,782,1).permuted(np.broadcast_to(np.arange(9,dtype=np.int16),(40,9)),axis=1)
        ns = study.b.stopping(panel,boards,cols)
        data = study.fit.values(panel)[boards,cols]
        result = study.stopped_points(panel,boards,cols,ns,0)
        for t in (.2,.3,.4):
            for i,n in enumerate(ns[t]):
                args = data[i,:n].tolist(),(order[i]+1).tolist(),t
                self.assertAlmostEqual(result[t][i],residual.individual(*args)['estimate_pct'])

    def test_aggregation(self):
        x = np.array([[0.,1.,3.,7.,1.,1.],[-1.,0.,2.,4.,0.,0.],[1.,2.,4.,10.,2.,2.]])
        y = x.copy()
        y[:,::2] -= 2
        def row(sample,mask):
            return dict(panel='XMC2016',method='test',sample=sample,target=.2,stop=24,exceed_pct=0,
                        **study.b.previous.stats(x,y,mask))
        pooled, = study.aggregate([row('fresh',slice(2)),row('confirm',slice(2,None))])
        for k,v in row('pooled',slice(None)).items():
            if isinstance(v,float):
                self.assertAlmostEqual(pooled[k],v)
            else:
                self.assertEqual(pooled[k],v)


if __name__=='__main__':
    unittest.main()
