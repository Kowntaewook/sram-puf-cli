"""Validate paired controls, held-out fitting and the 48-board verification CLI."""
import json
import math
from pathlib import Path
from statistics import fmean, NormalDist
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import paired48 as cli
import paired48_blend as blend
import paired48_followup_report as follow_report
import paired48_method as rule
import paired48_report as report
import interval_method as ci
import fold48_buffer

try:
    import numpy as np
    import paired48_audit as audit
    import paired48_fit as fit
    import paired48_study as study
except ModuleNotFoundError as exc:
    if exc.name!='numpy':
        raise
    np = None


class Development(unittest.TestCase):
    def test_selection(self):
        previous = report.prev.read('diagnosis')
        groups = report.focus_keys()
        old = {report.key(r) for r in previous if r['method']=='fold_excluded'
               and abs(r['bias_pp'])>abs(r['previous_bias']) and r['rmse_pp']>r['previous_rmse']}
        shared = {report.key(r) for r in previous if r['method']=='fold_year'
                  and abs(r['bias_pp'])>abs(r['previous_bias'])}
        self.assertEqual(groups,dict(transfer28=old,shared46=shared))
        self.assertEqual((len(old),len(shared),len(old & shared)),(28,46,7))
        rows = report.read('historical')
        self.assertEqual(len(rows),352)
        self.assertEqual(list(report.historical()),rows)
        for r in rows:
            self.assertAlmostEqual(r['mse_change'],r['bias_squared_change']+r['variance_change'])
            self.assertAlmostEqual(r['increase_pp'],abs(r['bias_pp'])-abs(r['previous_bias']))
        for group,repeated,confirmed in [('transfer28',28,28),('shared46',41,30)]:
            block = [r for r in rows if r['group']==group]
            self.assertEqual(sum(r['fresh'] and r['confirm'] for r in block),repeated)
            self.assertEqual(sum(r['increase_lower_pp']>0 for r in block),confirmed)

    def test_ablation(self):
        ab = report.read('ablation')
        self.assertEqual(len(ab),128)
        bank = {report.key(r):r for r in report.prev.read('ablation')}
        self.assertEqual({report.key(r) for r in ab},set(bank))
        self.assertAlmostEqual(sum(r['weight'] for r in ab),1)
        for r in ab:
            self.assertFalse(r['panel'].startswith(r['training']))
            old = bank[report.key(r)]
            self.assertAlmostEqual(r['fold_bias'],old['small_bias'])
            self.assertAlmostEqual(r['fold_year_bias'],old['shared_bias'])
            self.assertAlmostEqual(.7*r['common_bias']+.3*r['target_only_bias'],r['fold_year_bias'],places=8)
            self.assertAlmostEqual(sum(r[x] for x in ('level','location','triple','pair','residual','bounded')),
                                   r['fold_bias']-r['legacy_bias'])
            self.assertLessEqual(abs(r['paired_year_bias']),.98*abs(r['fold_year_bias'])+1e-8)
            self.assertLessEqual(r['paired_year_rmse'],.998*r['fold_year_rmse']+1e-8)

    def test_sensitivity(self):
        rows = report.read('sensitivity')
        self.assertEqual(len(rows),44)
        self.assertEqual(len({(r['training'],r['omitted'],r['method']) for r in rows}),44)
        for r in rows:
            self.assertEqual(r['rank'],7 if r['method']=='paired_transfer' else 5)
            self.assertEqual(r['cells'],64 if r['omitted']=='none' else
                             52 if r['omitted'] in ('block_04','block_08','block_11') else 60)
        for field in ('bias','rmse'):
            def gap(method):
                block = [r for r in rows if r['method']==method and r['omitted']=='none']
                return abs(fmean(r['eval_'+field]-r['train_'+field] for r in block))
            self.assertLess(gap('paired_transfer'),gap('fold_buffered'))

    @unittest.skipIf(np is None,'NumPy required')
    def test_single_year(self):
        rows = report.read('calibration')
        self.assertEqual(len(rows),176)
        params = rule.models()
        for k,v in audit.thresholds(rows).items():
            self.assertEqual(params[k],v)
        rng = np.random.default_rng(1759)
        stats = {}
        for p in rule.PANELS:
            for j in range(64):
                a = rng.normal(size=(30,97))
                a[:,1] = 1.
                stats[p+'_block_04',.2,j] = a.T@a
        for p in rule.PANELS:
            sub = {k:v for k,v in stats.items() if k[0].startswith(p)}
            self.assertEqual(fit.transfer(stats,p),fit.transfer(sub,p))
            self.assertEqual(tuple(j for j,v in enumerate(params[p],1) if v),fit.TRANSFER)
            changed = [r if r['panel'].startswith(p) else dict(r,residual965=999.) for r in rows]
            self.assertEqual(audit.thresholds(changed)['radius'][p],params['radius'][p])
            for t in rule.PREFIX:
                values = [r['residual965'] for r in rows if r['panel'].startswith(p) and r['target']==t]
                self.assertEqual(len(values),22)
                self.assertEqual(math.ceil(200*max(values))/200,params['radius'][p][str(t)])
        with self.assertRaises(ValueError):
            audit.thresholds(rows[:-1]+[rows[0]])
        with self.assertRaises(ValueError):
            fit.transfer({},'XMC2015')


class Live(unittest.TestCase):
    @unittest.skipIf(np is None,'NumPy required')
    def test_old_controls_and_live_paths(self):
        study.verify()
        self.assertEqual(study.GROUPS,report.FAMILIES)
        for panel in rule.PANELS:
            source, = [p for p in rule.PANELS if p!=panel]
            if panel=='XMC2015':
                ids,cols,_ = study.old.study.fit.draw15(811,350)
            else:
                ids,cols = study.budget.draw(panel,811,350)
            w = 'block_04'
            f,x,v,stops = study.assignments(panel,w,ids,cols)
            with np.load(study.boot.DATA/(panel.lower()+'.npz')) as archive:
                raw = archive['counts'][:,archive['windows'].tolist().index(w)].astype(float)
                pairs = raw*100/study.boot.metadata(panel)['bits']
            for t,ns in stops.items():
                n = rule.PREFIX[t]
                args = panel,w,f,ids,x,v,t,ns
                bank = study.intervals(*args)
                original = study.prev.intervals(*args)
                for m in ('guard_year','fold_year','legacy_excluded'):
                    np.testing.assert_allclose(bank[m],original[m],atol=1e-12,rtol=0)
                np.testing.assert_allclose(bank['fold_buffered'][0],original['fold_excluded'][0],atol=1e-12)
                np.testing.assert_array_equal(bank['fold_buffered'][1],fold48_buffer.radius(source,t))
                for stop in set(ns):
                    i = np.flatnonzero(ns==stop)[0]
                    prefix = [dict(pairs_pct=pairs[ids[i,j]].tolist(),mismatches=0,
                                   triple=[k+1 for k in study.boot.TRIPLES[cols[i,j]]]) for j in range(n)]
                    data = dict(prefix=prefix,continuation_pct=x[i,n:stop].tolist())
                    for year,name in ((None,'paired_year'),(source,'paired_transfer')):
                        live = cli.calculate(data,len(f),t,int(stop),year)
                        self.assertAlmostEqual(live['verification_pct'],bank[name][0,i]+f.mean())
                        self.assertAlmostEqual(live['width_pp'],2*bank[name][1,i])
                        self.assertEqual(live['records'],9*n+3*max(0,stop-n))
                        self.assertEqual(live['training'],year or 'both')
                records = list(study.scores(bank,panel,'fresh',t,'all',np.ones(len(ns),bool)))
                for ref,_,candidate in study.GROUPS:
                    for m,other in ((ref,candidate),(candidate,ref)):
                        r = next(q for q in records if q['method']==m)
                        self.assertEqual(r['cross_hits'],int((abs(bank[m][0])<=bank[other][1]).sum()))
                        self.assertEqual(r['wider'],int((bank[m][1]>bank[ref][1]).sum()))

    def test_plan(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        plan = cli.plan(143,.5,42)
        self.assertEqual(len({r['board'] for r in plan}),48)
        self.assertEqual(sum(r['draws'] for r in plan),24*160)
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,24,'bad')
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,48,'XMC2015')
        for source in (None,*rule.PANELS):
            a = cli.calculate(data,143,.5,24,source)
            self.assertEqual(a['union_boards'],24)
        data['prefix'][-1]['triple'] = data['prefix'][0]['triple']
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,24)


class Replay(unittest.TestCase):
    def test_paired_counts(self):
        for view in ('ordinary','rare','extra'):
            rows = report.read(view)
            by = {(r['panel'],r['target'],r['stop'],r['method'],r['sample']):r for r in rows}
            self.assertEqual(len(by),len(rows))
            for r in rows:
                m = r['method']
                key = r['panel'],r['target'],r['stop']
                ref = by[key+(report.REFERENCE[m],r['sample'])]
                self.assertEqual(r['invalid'],0)
                self.assertEqual(r['under']+r['over']+r['hits'],r['trials'])
                self.assertEqual(r['hits']-ref['hits'],r['gained']-r['lost'])
                self.assertAlmostEqual(r['bias_delta_pp'],r['bias_pp']-ref['bias_pp'])
                self.assertAlmostEqual(r['mse_delta'],r['rmse_pp']**2-ref['rmse_pp']**2)
                self.assertEqual(r['near'],ci.coverage(r['hits'],r['trials'])['near'])
                z = NormalDist().inv_cdf(1-.05/176)
                self.assertEqual(r['simultaneous95'],
                                 int(r['hits']-.95*r['trials']>=z*math.sqrt(.95*.05*r['trials'])))
                if r['sample']=='pooled':
                    parts = [by[key+(m,s)] for s in ('fresh','confirm')]
                    for k in ('trials','hits','under','over','gained','lost','wider','cross_hits'):
                        self.assertEqual(r[k],sum(p[k] for p in parts))
                    for delta,m2,se in [('bias_delta_pp','delta_second_moment','bias_delta_mcse_pp'),
                                        ('mse_delta','mse_second_moment','mse_delta_mcse')]:
                        n = r['trials']
                        second = sum(q[m2]*q['trials'] for q in parts)/n
                        self.assertAlmostEqual(r[se],math.sqrt(max(0,second-r[delta]**2)/(n-1)))

    def test_replay_population(self):
        main = report.read('xmc')
        self.assertEqual(main,list(report.primary()))
        ordinary = report.prev.cells(report.read('ordinary'))
        for (p,t,k),bank in report.prev.cells(main).items():
            self.assertEqual(set(bank),set(report.METHODS))
            for m,r in bank.items():
                if t==.5 and k==48:
                    self.assertEqual(r['source'],'conditional')
                    self.assertEqual(r['trials'],180000)
                else:
                    self.assertEqual(r['source'],'ordinary')
                if k=='all':
                    self.assertEqual(r['trials'],1200000)
                    for field in ('hits','trials','under','over'):
                        self.assertEqual(r[field],sum(ordinary[p,t,j][m][field] for j in (24,36,48)))
        for r in report.read('extra'):
            self.assertEqual(r['stop'],'all')
            self.assertEqual(r['trials'],1200000 if r['sample']=='pooled' else 600000)
        self.assertEqual(sum(r['retained'] for r in report.read('proposals')),1080000)

    def test_reporting(self):
        self.assertEqual(list(report.historical()),report.read('historical'))
        main,extra = report.read('xmc'),report.read('extra')
        sets = {s:report.groups(main,extra,s) for s in ('fresh','confirm','pooled')}
        d = list(report.diagnosis(sets['pooled']))
        self.assertEqual(d,report.read('diagnosis'))
        self.assertEqual(len(d),352)
        self.assertEqual(sum(r['focus'] for r in d),74)
        for r in d:
            if r['method']=='paired_transfer':
                self.assertFalse(r['panel'].startswith(r['training']))
                self.assertIn(r['training'],rule.PANELS)
                base = rule.models()['radius'][r['training']][str(r['target'])]
                self.assertGreaterEqual(r['width_pp'],2*base-1e-12)
                self.assertLessEqual(r['width_pp'],2*base+.1+1e-12)
                self.assertAlmostEqual(r['previous_width_pp'],2*fold48_buffer.radius(r['training'],r['target']))
            else:
                self.assertEqual(r['training'],'both')
            self.assertLessEqual(r['gain_lower_pp'],r['abs_gain_pp']+1e-14)
            self.assertGreaterEqual(r['gain_upper_pp'],r['abs_gain_pp']-1e-14)
        summary = [r for s,v in sets.items() for r in report.summary(v,s)]
        self.assertEqual(summary,report.read('summary'))
        for name,count in report.COUNTS.items():
            self.assertEqual(len(sets['pooled'][name]),count)
        def key(row):
            return row['panel'],row['target'],row['stop']
        expected = {key(r) for r in report.read('ablation')}
        for grouped in sets.values():
            self.assertEqual({key(b['paired_transfer']) for b in grouped['core128']},expected)
        with self.assertRaises(ValueError):
            report.groups(main,extra+extra)
        with self.assertRaises(ValueError):
            report.groups(main,[])

    def test_primary_goals(self):
        rows = {(r['group'],r['method']):r for r in report.read('summary') if r['sample']=='pooled'}
        for ref,_,candidate in report.FAMILIES:
            self.assertEqual(rows['total',candidate]['observed95'],176)
            focus = 'transfer28' if candidate=='paired_transfer' else 'shared46'
            for group in (focus,'total'):
                for metric in ('abs_bias_pp','rmse_pp'):
                    self.assertLess(rows[group,candidate][metric],rows[group,ref][metric])
            for metric in ('width_pp','mean_excess_pp'):
                self.assertLess(rows['total',candidate][metric],rows['total',ref][metric])

    def test_cost(self):
        bills = report.read('cost')
        self.assertEqual(len(bills),1728)
        for r in bills:
            self.assertLessEqual(r['peak'],48)
            if r['method'].startswith('paired_'):
                for control in ('fold_year','fold_buffered','balanced'):
                    self.assertIn(dict(r,method=control),bills)
        self.assertEqual(list(report.budgets()),report.read('budget'))

    def test_cli_standard_library(self):
        def call(*args):
            cmd = [sys.executable,'-BS','src/paired48.py',*args,'--format','json']
            return subprocess.run(cmd,cwd=ROOT,text=True,capture_output=True)
        for group,n in [('transfer28',28),('shared46',46)]:
            for view in ('historical','diagnosis'):
                res = call('--view',view,'--group',group)
                self.assertEqual(res.returncode,0,res.stderr)
                self.assertEqual(len(json.loads(res.stdout)),n)
        self.assertEqual(call('--source','XMC2016').returncode,2)
        args = ['--input','examples/center48.json','--total','143','--target-rmse','.5','--stop','24']
        for source in rule.PANELS:
            row, = json.loads(call(*args,'--source',source).stdout)
            self.assertEqual(row['training'],source)
            self.assertEqual(row['method'],'paired_transfer')
        self.assertEqual(call(*args,'--source','XMC2017').returncode,2)
        row, = json.loads(call(*args).stdout)
        self.assertEqual(row['method'],'paired_year')


class Followup(unittest.TestCase):
    def test_followup_goals(self):
        rows = {(r['sample'],r['group'],r['method']):r for r in report.read('blend_summary')}
        for sample in ('fresh','confirm','pooled'):
            base,first,blend_result = [rows[sample,'total',m] for m in follow_report.METHODS]
            self.assertEqual(blend_result['observed95'],176)
            for metric in ('abs_bias_pp','rmse_pp','width_pp','mean_excess_pp'):
                self.assertLess(blend_result[metric],base[metric])
            for metric in ('over99','both_worse'):
                self.assertLess(blend_result[metric],first[metric])
            self.assertEqual(rows[sample,'transfer28','blend_transfer']['both'],28)
        self.assertEqual(rows['pooled','total','blend_transfer']['simultaneous95'],176)
        losses = rows['pooled','new28','blend_transfer']
        self.assertEqual((losses['bias_better'],losses['rmse_better'],losses['both_worse']),(0,17,11))

    def test_calibration(self):
        rows = report.read('blend_calibration')
        self.assertEqual({report.key(r) for r in rows},{report.key(r) for r in report.read('calibration')})
        self.assertEqual(len(rows),176)
        for source in rule.PANELS:
            sub = [r for r in rows if r['panel'].startswith(source+'_')]
            self.assertEqual(len(sub),88)
            worst = max(r['normalized96'] for r in sub)
            for t,n in rule.PREFIX.items():
                self.assertEqual(blend.BASE[source][t],math.ceil(200*worst*math.sqrt(24/n))/200)

    @unittest.skipIf(np is None,'NumPy required')
    def test_blend_paths(self):
        import paired48_followup as follow
        for p in rule.PANELS:
            other, = [x for x in rule.PANELS if x!=p]
            ids,cols = follow.draw(p,900,350)
            w = study.old.WINDOWS[0]
            f,x,v,stops = study.assignments(p,w,ids,cols)
            with np.load(study.boot.DATA/(p.lower()+'.npz')) as src:
                counts = src['counts'][:,src['windows'].tolist().index(w)]
            pairs = 100.*counts/study.boot.metadata(p)['bits']
            for t,n in rule.PREFIX.items():
                ns = stops[t]
                bank = study.intervals(p,w,f,ids,x,v,t,ns)
                a,b,m,h = follow.errors(p,w,f,ids,x,v,n,other)
                np.testing.assert_allclose(a,bank['fold_buffered'][0],atol=1e-12,rtol=0)
                np.testing.assert_allclose(b,bank['paired_transfer'][0],atol=1e-12,rtol=0)
                np.testing.assert_allclose(rule.models()['radius'][other][str(t)]+
                                           np.clip(m-.21*h-.1,0,.05),bank['paired_transfer'][1],atol=1e-12,rtol=0)
                prefix = [dict(pairs_pct=pairs[ids[0,j]].tolist(),mismatches=0,
                               triple=[k+1 for k in study.boot.TRIPLES[cols[0,j]]]) for j in range(n)]
                obj = dict(prefix=prefix,continuation_pct=x[0,n:ns[0]].tolist())
                live = blend.calculate(obj,len(f),t,int(ns[0]),other)
                self.assertAlmostEqual(live['verification_pct'],.25*a[0]+.75*b[0]+f.mean())
                self.assertAlmostEqual(live['width_pp'],2*(blend.BASE[other][t]+blend.allowance(m[0],h[0])))
                self.assertEqual(live['union_boards'],max(n,ns[0]))

    def test_counts(self):
        data = report.read('blend')
        bank = {(report.key(r),r['method'],r['sample']):r for r in data}
        self.assertEqual(len(data),176*3*3)
        self.assertEqual(len(bank),len(data))
        self.assertEqual(list(follow_report.summary(data)),report.read('blend_summary'))
        for r in data:
            n = r['trials']
            self.assertEqual(r['invalid'],0)
            self.assertEqual(n,r['hits']+r['over']+r['under'])
            self.assertAlmostEqual(100*r['hits']/n,r['coverage_pct'])
            control = bank[report.key(r),'fold_buffered',r['sample']]
            self.assertEqual(r['hits']-control['hits'],r['gained']-r['lost'])
            self.assertAlmostEqual(r['bias_delta_pp'],r['bias_pp']-control['bias_pp'])
            self.assertAlmostEqual(r['mse_delta'],r['rmse_pp']**2-control['rmse_pp']**2)
            if r['stop']=='all' or (r['stop']==48 and r['target']==.5):
                self.assertEqual(n,(600000 if r['stop']=='all' else 90000)*(2 if r['sample']=='pooled' else 1))
            if r['sample']=='pooled':
                for k in ('trials','hits','under','over','gained','lost','wider','cross_hits'):
                    self.assertEqual(r[k],sum(bank[report.key(r),r['method'],s][k] for s in ('fresh','confirm')))

    def test_cli(self):
        cmd = [sys.executable,'-BS','src/paired48.py','--format','json','--blend','--input',
               'examples/center48.json','--total','143','--target-rmse','.5','--stop','24']
        self.assertEqual(subprocess.run(cmd,cwd=ROOT,capture_output=True).returncode,2)
        row, = json.loads(subprocess.check_output(cmd+['--source','XMC2016'],cwd=ROOT))
        self.assertEqual(row['method'],'blend_transfer')
