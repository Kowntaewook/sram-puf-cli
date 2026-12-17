"""Check paired data, acquisition constraints, costs and the frozen decision."""
import json
from pathlib import Path
import random
from statistics import stdev
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))

import boot
import correction
import cost
import efficiency as cli
import efficiency_plan as plan
import efficiency_study as study
import joint_study
import residual


class Acquisition(unittest.TestCase):
    def test_original_assignments_and_prefixes(self):
        rng = random.Random(88)
        draws = joint_study.assignments(143,88,60)
        values = boot.load_scores('XMC2016')['no_first']
        cfg = cost.assumptions()
        for indices,slot in draws:
            boards,perm,cols = plan.draw(rng,len(values))
            self.assertEqual(list(indices),[84*i+j for i,j in zip(boards,cols*4)])
            self.assertEqual(perm.index(0),slot)
            for n in boot.CHECKS:
                groups = [boot.TRIPLES[c] for c in (cols*4)[:n]]
                full,skip,_ = plan.usage('XMC2016',cols,n,cfg)
                self.assertEqual(full[:2],(n,n*101))
                self.assertEqual(skip[:2],(n,sum(max(plan.XMC[j] for j in g) for g in groups)))
                self.assertLessEqual(skip[2],full[2])
                full,skip,ideal = plan.usage('STM32',cols,n,cfg)
                reads = sum(1 for b,c in enumerate(cols*4) for j in boot.TRIPLES[c] if b<n or j!=8)
                self.assertEqual(full,(48,144,9))
                self.assertEqual(skip,(48,reads,9))
                self.assertEqual(ideal,(n,3*n,9))
                before,after,_ = plan.usage(cli.P6,cols,n,cfg)
                self.assertEqual(before,(n,n*10,0))
                self.assertEqual(after[1],sum(max(g)+2 for g in groups))
            path = [values[i][j] for i,j in zip(boards,cols*4)]
            order = [i+1 for i in perm]
            before = residual.individual(path,order)
            gated = residual.individual(path[:before['boards']],order)
            for field in ('estimate_pct','boards','shift_pp'):
                self.assertEqual(before[field],gated[field])

    def test_cost_and_days(self):
        for panel in plan.CHIPS:
            for n in boot.CHECKS:
                fixed = plan.Plan(n,3,'balanced')
                old = cost.price(dict(chip=panel,boards=n,k=3,reads=3*n,design='balanced'),cost.assumptions())
                new = plan.bill(panel,'base',*plan.fixed_use(panel,fixed))
                self.assertEqual(new[0],old['cost_krw'])
                self.assertEqual(new[1],old['hardware_krw'])
                self.assertAlmostEqual(new[2],old['rig_hours'])
        self.assertEqual(plan.session_days([6,5,2,2],360,1),2)
        self.assertEqual(plan.session_days([7,5,6],360,1),3)
        with self.assertRaises(ValueError):
            plan.session_days([11],360,1)
        with self.assertRaises(ValueError):
            plan.bill(cli.P6,'base',24,240,0)
        self.assertEqual(plan.bill('STM32','prepaid48',30,90,9)[1],48*30745)

    def test_fixed_grid_and_analytic_risk(self):
        self.assertEqual(len(plan.PLANS),521)
        cached = {plan.Plan(int(r['boards']),int(r['k']),r['design']):r
                  for r in study.taltech.read_csv(ROOT/'results/cost_candidates.csv') if r['chip']=='STM32'}
        panel = correction.calendar_panel()
        tables,risks = study.fixed_risks('STM32',panel,correction.nine_mean(panel))
        for name,p in plan.PLANS.items():
            self.assertAlmostEqual(risks[name],float(cached[p]['rmse_pp']),places=11)
            self.assertEqual(plan.bill('STM32','base',*plan.fixed_use('STM32',p))[0],
                             int(cached[p]['cost_krw']))
        arms = ['independent_30x3','balanced_48x3','independent_54x2','shared_16x9']
        def simulate(names):
            return study.fixed_errors(names,tables,correction.nine_mean(panel),42,100)
        together = simulate(arms)
        for name in arms:
            self.assertEqual(together[name],simulate([name])[name])

    def test_paired_statistics(self):
        a,b = [0.,.5,.6,.7],[.6,.5,.4,.2]
        r = study.paired(a,b,.5)
        self.assertEqual((r['created'],r['saved']),(1,2))
        self.assertEqual(r['before_exceed'],50.)
        self.assertEqual(r['after_exceed'],25.)
        self.assertAlmostEqual(r['exceed_mcse'],stdev([100,0,-100,-100])/2)
        influence = [w*w/(2*r['after_rmse'])-v*v/(2*r['before_rmse']) for v,w in zip(a,b)]
        self.assertAlmostEqual(r['rmse_mcse'],stdev(influence)/2)
        self.assertFalse(r['passed'])
        self.assertTrue(study.paired(a,a,.5)['passed'])


class Study(unittest.TestCase):
    def test_replay_and_selection(self):
        study.verify()
        screen = cli.read('screen')
        self.assertEqual(len(screen),2*4*(521+4))
        for r in cli.read('development'):
            old = study.previous()[r['panel'],r['lane'],r['target']]
            for field,unit in [('rmse','pp'),('exceed','pct')]:
                self.assertAlmostEqual(old[r['method']+'_'+field+'_'+unit],r['before_'+field],places=11)
        for r in cli.read('selection'):
            if r['scenario']=='base':
                valid = [v['base_krw'] for v in screen if v['panel']==r['panel']
                         and v['target']==r['target'] and v['passed']]
                self.assertEqual(min(valid),r['after_cost_krw'])
        self.assertEqual(len(list(cli.decisions())),60)
        for r in cli.read('accuracy'):
            ok = True
            for name in ('rmse','exceed'):
                delta = r['after_'+name]-r['before_'+name]
                ok &= delta+2*r[name+'_mcse']<=1e-12
                if r['plan']=='skip':
                    self.assertEqual(delta,0.)
            self.assertEqual(bool(r['passed']),ok)

    def test_savings_and_cost_basis(self):
        def get(panel,case='base'):
            row, = cli.results([panel],.4,case,'fixed','residual')
            return row
        stm = get('STM32')
        self.assertEqual(stm['plan'],'independent_30x3')
        self.assertEqual(stm['saved_krw'],570411)
        self.assertLess(stm['ideal_krw'],stm['after_cost_krw'])
        self.assertLess(stm['all48_rmse'],stm['after_rmse'])
        self.assertLess(stm['after_rmse'],stm['before_rmse'])
        self.assertLess(stm['after_exceed'],stm['before_exceed'])
        prepaid = get('STM32','prepaid48')
        self.assertEqual((prepaid['after_boards'],prepaid['after_purchased']),(32,48))
        a = get('XMC2016')
        self.assertEqual(a['before_rmse'],a['after_rmse'])
        self.assertEqual(a['before_exceed'],a['after_exceed'])
        self.assertLess(a['after_cycles'],a['before_cycles'])
        self.assertGreater(get('XMC2016','owned')['saved_pct'],a['saved_pct'])
        self.assertEqual(get('XMC2016','archive')['saved_pct'],0.)
        self.assertIsNone(get(cli.P6)['saved_krw'])

    def test_failure_falls_back(self):
        # A failure in a different calibration must block the plan for both.
        load = cli.read
        def altered(name):
            rows = load(name)
            for r in rows:
                if (name in ('accuracy','validation') and r['sample']=='confirm' and r['panel']=='STM32'
                        and r['plan']!='skip' and r.get('lane','holdout')=='holdout'):
                    r['passed'] = 0
            return rows
        with patch.object(cli,'read',altered):
            row, = cli.results(['STM32'],.4,'base','fixed','residual')
            self.assertEqual(row['plan'],'skip')
            self.assertEqual(row['after_rmse'],row['before_rmse'])
            self.assertFalse(row['savings_confirmed'])

    def test_commands(self):
        def invoke(*args,ok=True):
            r = subprocess.run([sys.executable,'-BS',str(ROOT/'src/efficiency.py'),'--format','json',*args],
                               capture_output=True,text=True)
            self.assertEqual(r.returncode,0 if ok else 2,r.stderr)
            if ok:
                return json.loads(r.stdout)
        self.assertEqual(len(invoke('--view','split')),6)
        stm = invoke('--chip','STM32','--view','schedule','--seed','1')
        self.assertEqual(len(stm),30)
        self.assertTrue(all(len(set(r['positions'].split()))==3 for r in stm))
        xmc = invoke('--chip','XMC2016','--view','schedule')
        self.assertEqual(len(xmc),48)
        for row in xmc:
            self.assertEqual(max(map(int,row['positions'].split())),row['run_through'])
        invoke('--view','schedule',ok=False)
        invoke('--seed','5',ok=False)
        invoke('--target-rmse','0.25',ok=False)


if __name__=='__main__':
    unittest.main()
