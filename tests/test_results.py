"""Regression tests for the published example. No online data or user identifiers."""
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from analyze import ROOT, read_panel
from design import REPEATS, recommended
from matched import cycles,daily_risk

class FixedPanelChecks(unittest.TestCase):
    def test_means_and_winners(self):
        panel,_=read_panel(ROOT/'data')
        self.assertAlmostEqual(panel.sum()/(84*9*8),4.705913079478753,places=10)
        actual=recommended(panel,REPEATS)
        for d,n,v in [('shared',36,.32609588235),('independent',72,.10403850209),
                      ('balanced',72,.08982536957)]:
            self.assertEqual(actual[d][0],n)
            self.assertAlmostEqual(actual[d][1],v,places=9)

    def test_daily_comparison(self):
        p,_=read_panel(ROOT/'data')
        x=p[:,*np.triu_indices(9,1)]
        rmse=np.sqrt(sum(daily_risk(x,cycles())))
        self.assertAlmostEqual(rmse,.094038891529,places=9)

if __name__=='__main__':
    unittest.main()
