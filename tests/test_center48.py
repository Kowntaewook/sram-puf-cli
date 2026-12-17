"""Frozen XMC focus, paired simulation accounting and live audit checks."""
from collections import defaultdict
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
import center48 as cli
import center48_report as report
import interval_method as ci

try:
    import numpy as np
    import center48_study as study
except ModuleNotFoundError as exc:
    if exc.name != 'numpy':
        raise
    np = None


class Replay(unittest.TestCase):
    def test_pairing(self):
        for view in ('ordinary', 'rare', 'extra'):
            groups = defaultdict(lambda: defaultdict(dict))
            for r in report.read(view):
                groups[r['panel'],r['target'],r['stop']][r['method']][r['sample']] = r
                self.assertEqual(r['near'], ci.coverage(r['hits'], r['trials'])['near'])
                self.assertEqual(r['invalid'], 0)
            for methods in groups.values():
                ref = methods['balanced']['pooled']
                for name, samples in methods.items():
                    total = samples['pooled']
                    a, b = samples['fresh'], samples['confirm']
                    for k in ('hits','trials','gained','lost'):
                        self.assertEqual(total[k], a[k]+b[k])
                    self.assertEqual(total['hits']-methods['nearby']['pooled']['hits'],
                                     total['gained']-total['lost'])
                    self.assertAlmostEqual(total['bias_delta_pp'], total['bias_pp']-ref['bias_pp'])
                    n = total['trials']
                    second = sum(r['trials']*r['delta_second_moment'] for r in (a,b))/n
                    self.assertAlmostEqual(total['bias_delta_mcse_pp'],
                                           math.sqrt(max(0,second-total['bias_delta_pp']**2)/(n-1)))
                    if name != 'nearby':
                        self.assertEqual(total['width_pp'], ref['width_pp'])

    def test_frozen_focus_and_diagnosis(self):
        previous = report.by_condition(report.prior.read('xmc'), 'all')
        diagnosis = report.read('diagnosis')
        focus = {(r['panel'],r['target']) for r in diagnosis if r['focus']}
        self.assertEqual(len(focus), 20)
        self.assertEqual(focus, {k for k, v in previous.items()
                         if abs(v['balanced']['bias_pp']) > abs(v['nearby']['bias_pp'])})
        for r in diagnosis:
            self.assertAlmostEqual(r['previous_balanced'], -r['mean_minus_median']
                +sum(r[k] for k in ('level_offset','target_offset','stop_offset','bit_residual')))
            self.assertAlmostEqual(r['abs_gain_pp'], abs(r['balanced_bias'])-abs(r['weighted_bias']))
            self.assertGreater(r['gain_lower_pp'], 0)
        self.assertEqual(sum(abs(r['weighted_bias']) > abs(r['nearby_bias']) for r in diagnosis), 8)
        self.assertEqual(list(report.summary(report.read('xmc'), focus, report.read('extra'))),
                         report.read('summary'))

    def test_separate_conditional_decisions(self):
        self.assertEqual(list(report.primary()), report.read('xmc'))
        regular = [r for r in report.read('ordinary') if r['method']=='weighted' and r['sample']=='pooled']
        self.assertEqual(sum(r['near'] for r in regular if isinstance(r['stop'], int)), 67)
        for r in regular:
            if r['stop'] != 'all':
                continue
            block = {q['stop']:q for q in regular if (q['panel'],q['target'])==(r['panel'],r['target'])}
            self.assertEqual(r['trials'], 2400000)
            for k in ('trials','hits'):
                self.assertEqual(r[k],block[48][k]+block['early'][k])
                self.assertEqual(block['early'][k],block[24][k]+block[36][k])
        checks = [r for r in report.read('xmc') if r['method']=='weighted' and r['sample']=='pooled']
        self.assertEqual((len(checks), sum(r['near'] for r in checks)), (120,120))
        self.assertEqual(sum(r['source']=='conditional' for r in checks), 6)
        for r in checks:
            if (r['target'],r['stop']) == (.5,48):
                self.assertEqual((r['source'],r['trials']), ('conditional',180000))
        additional = [r for r in report.read('extra') if r['method']=='weighted' and r['sample']=='pooled']
        self.assertEqual((len(additional),sum(r['near'] for r in additional)), (56,46))

    def test_invoices(self):
        bills = report.read('cost')
        self.assertEqual(len(bills), 864)
        for r in bills:
            self.assertLessEqual(r['peak'], 48)
            if r['method']=='weighted':
                self.assertIn(dict(r,method='balanced'),bills)
        self.assertEqual(list(report.budgets()), report.read('budget'))

    @unittest.skipIf(np is None, 'NumPy required')
    def test_frozen_filter_and_calculation(self):
        study.verify()
        self.assertEqual(list(report.diagnosis(report.read('xmc'))), report.read('diagnosis'))
        with TemporaryDirectory() as tmp:
            exe = study.rare.build(tmp)
            rows, totals = study.conditional(exe, 'XMC2015', 'fresh', 50)
            self.assertEqual(len(rows), 15)
            self.assertTrue(all(r['retained']==50 for r in totals))
        panels = 'XMC2016'
        ids, cols = study.budget.draw(panels, 811, 300)
        y, selected, var, stops = study.assignments(panels, 'block_04', ids, cols)
        with np.load(study.boot.DATA/'xmc2016.npz') as archive:
            data = archive['counts'][:,archive['windows'].tolist().index('block_04')].astype(float)
            pairs = data*100/study.boot.metadata(panels)['bits']
        for t, ns in stops.items():
            n = cli.rule.old.base.prefix(len(y), t)
            bank = study.intervals(y, ids, selected, var, 811, t, ns)
            rng = np.random.default_rng([811,len(y),n,925])
            x = rng.binomial(160, y[ids[:,:n]]/100)
            for stop in np.unique(ns):
                i = np.flatnonzero(ns==stop)[0]
                prefix = [dict(pairs_pct=pairs[ids[i,j]].tolist(), mismatches=int(x[i,j]),
                               triple=[k+1 for k in study.boot.TRIPLES[cols[i,j]]]) for j in range(n)]
                result = cli.calculate(dict(prefix=prefix,continuation_pct=selected[i,n:stop].tolist()),
                                       len(y),t,int(stop))
                self.assertAlmostEqual(result['verification_pct'],bank['weighted'][0,i]+y.mean())
                self.assertAlmostEqual(result['width_pp'],2*bank['balanced'][1,i])
                self.assertEqual(result['records'],9*n+3*max(0,stop-n))


class Live(unittest.TestCase):
    def test_planning_and_stop_checks(self):
        data = json.loads((ROOT/'examples/center48.json').read_text())
        expected = cli.rule.schedule(143,.5,42)
        plan = cli.plan(143,.5,42)
        self.assertEqual(len({r['board'] for r in plan}),48)
        self.assertEqual([r['triple'] for r in plan[:24]],[r['triple'] for r in expected])
        self.assertEqual(cli.calculate(data,143,.5,24)['records'],216)
        with self.assertRaises(ValueError):
            cli.calculate(dict(data,continuation_pct=[3.]*24),143,.5,48)
        with self.assertRaises(ValueError):
            cli.calculate(dict(data,continuation_pct=[3.]),143,.5,24)
        data['prefix'][-1]['triple'] = data['prefix'][0]['triple']
        with self.assertRaises(ValueError):
            cli.calculate(data,143,.5,24)

    def test_bounds_and_tail_freeze(self):
        self.assertAlmostEqual(cli.rule.weight(3,3,5),.3)
        self.assertAlmostEqual(cli.rule.weight(15,3,0),3.)
        self.assertAlmostEqual(cli.rule.correction(3,10,.75,1,0),.75)
        self.assertAlmostEqual(cli.rule.correction(3,10,-.76,1,0),-.76)
        self.assertAlmostEqual(cli.rule.correction(3,1,.1,1,0),-.75)

    def test_cli_without_site_packages(self):
        def call(*args):
            cmd = [sys.executable,'-BS','src/center48.py',*args,'--format','json']
            return subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True)
        self.assertEqual(len(json.loads(call('--view','diagnosis','--focus').stdout)),20)
        self.assertEqual(len(json.loads(call('--view','rare','--method','weighted').stdout)),6)
        live = ['--total','143','--target-rmse','.5']
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42').stdout)),48)
        self.assertEqual(len(json.loads(call(*live,'--schedule','--seed','42','--addresses','100').stdout)),3840)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','24').returncode,0)
        self.assertEqual(call(*live,'--input','examples/center48.json','--stop','36').returncode,2)
