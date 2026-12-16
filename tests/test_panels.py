from pathlib import Path
import unittest,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from replicate import datasets,all_panels
from design import all_scores,exact_variances,recommended,REPEATS
from matched import daily_risk,cycles
from diagnostics import decompose
from cost import library,price,assumptions
import boot
class PanelTests(unittest.TestCase):
    def test_boot_scores_and_reference(self):
        for year in (2015, 2016):
            chip = f'XMC{year}'
            archive = dict(datasets(year))
            reduced = boot.load_scores(chip)
            row = boot.bias_rows(chip)[0]
            for window in boot.WINDOWS:
                _, scores = all_scores(archive[window], 3)
                np.testing.assert_allclose(reduced[window], scores, rtol=1e-12)
                var = sum(exact_variances(scores, 48)['balanced'])
                shift = scores.mean() - row['reference_pct']
                self.assertAlmostEqual(shift, row[window + '_bias_pp'], places=12)
                self.assertAlmostEqual(var + shift**2, row[window + '_rmse_pp']**2, places=12)

    def test_crossover(self):
        for year,n in [(2015,144),(2016,143)]:
            z=dict(datasets(year))
            self.assertEqual(z['spread'].shape,(n,9,9))
            np.testing.assert_array_equal(z['spread'][:,1:,1:],z['no_first'][:,1:,1:])
            self.assertEqual(recommended(z['spread'],REPEATS)['balanced'][0],48)
            self.assertEqual(recommended(z['no_first'],REPEATS)['balanced'][0],72 if year==2015 else 48)
    def test_pair_identity(self):
        c=cycles()
        for name,w,p in all_panels():
            _,x=all_scores(p,2)
            gain=sum(daily_risk(x,c))-sum(exact_variances(x,72)['balanced'])
            self.assertAlmostEqual(gain,decompose(p)['mse_gain_pp2'],places=12)
    def test_cost_generation(self):
        for chip in ['STM32','XMC2015','XMC2016']:
            designs=library(chip)
            self.assertEqual(len(designs),521)
            self.assertTrue(all(price(r,assumptions())['cost_krw']>=0 for r in designs))
if __name__=='__main__':unittest.main()
