"""CLI tests run with plain Python including -S, which disables third-party packages."""
import itertools, collections, sys, subprocess, unittest, json, csv
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import puf
import cost

class CLI(unittest.TestCase):
    def run_cli(self,*args,code=0):
        result=subprocess.run([sys.executable,'-S',str(ROOT/'puf.py'),*args],capture_output=True,text=True)
        self.assertEqual(result.returncode,code,result.stderr)
        return result.stdout
    def test_all_default_cases(self):
        cases=puf.read('cost_winners.csv')
        self.assertEqual(len(cases),54)
        for r in cases:
            result=puf.select(r['chip'],cost.assumptions(),int(r['budget_krw']),144,r['exact_144']=='True')
            self.assertEqual(bool(result['solutions']),r['feasible']=='True')
            if result['solutions']:
                actual=result['solutions'][0]
                for col in ('boards','k','design','cost_krw'):
                    self.assertEqual(str(actual[col]),r[col])
    def test_schedule_certificates(self):
        for k,b in cost.MIN_B.items():
            blocks=cost.basic(k)
            self.assertEqual(len(blocks),b)
            pairs=collections.Counter(pair for block in blocks for pair in itertools.combinations(block,2))
            self.assertEqual(len(pairs),36)
            self.assertEqual(len(set(pairs.values())),1)
    def test_formats_and_options(self):
        r=json.loads(self.run_cli('optimize','--budget','1,000,000','--chip','all','--format','json'))
        self.assertEqual([q['solutions'][0]['boards'] for q in r['results']],[28,24,24])
        text=self.run_cli('optimize','--budget','1000000','--exact','--top','1','--format','csv')
        self.assertEqual(list(csv.DictReader(text.splitlines()))[0]['cost_krw'],'882393')
        self.assertIn('72 × 2',self.run_cli('optimize','--owned','84','--budget','150000'))
        self.assertEqual(len(json.loads(self.run_cli('compare','--format','json'))),3)
        self.assertEqual(len(json.loads(self.run_cli('compare','--format','json','--all-windows'))),29)
    def test_invalid(self):
        for flag,num in [('--owned','-1'),('--reads','145'),('--setup-min','nan'),('--staff-pct','105')]:
            self.run_cli('optimize','--budget','1000000',flag,num,code=2)
        self.assertIn('636,433',self.run_cli('optimize','--budget','500000','--exact',code=1))
    def test_data_and_schedule_bounds(self):
        for chip in puf.CHIPS:
            q=puf.select(chip,cost.assumptions(),4000000,96,True,top=0)
            for r in q['solutions']:
                self.assertEqual(r['reads'],96)
                self.assertEqual(r['physical_cycles'],96 if chip=='STM32' else r['boards']*101)
    def test_zero_cost(self):
        x=self.run_cli('optimize','--budget','0','--owned','72','--hourly','0','--format','json')
        self.assertEqual(json.loads(x)['results'][0]['solutions'][0]['cost_krw'],0)

if __name__=='__main__':unittest.main()
