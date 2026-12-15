"""Independent checks of analytic risks and the reduced panel."""
import sys, unittest
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from analyze import read_panel, ROOT
from matched import cycles, probabilities, daily_risk
from design import make_blocks, REPEATS, all_scores, exact_variances

class DesignChecks(unittest.TestCase):
    def test_blocks(self):
        for k in REPEATS:
            blocks=make_blocks(k)
            self.assertEqual(blocks.shape,(144//k,k))
            counts=Counter(pair for b in blocks for pair in combinations(b,2))
            self.assertEqual(set(counts),set(combinations(range(9),2)))
            self.assertEqual(len(set(counts.values())),1)
            self.assertEqual(set(Counter(blocks.ravel()).values()),{16})

    def test_enumerated_small_case(self):
        # 4 boards, 3 possible date pairs, sample 3 boards. Exhaustive permutation test.
        scores=np.array([[4,6,7],[4,2,4],[1,1,0],[2,1,2]],dtype=float)
        for replace in (False,True):
            variances=exact_variances(scores,3,replace)
            for name,schedules in [('balanced',list(permutations(range(3)))),
                                   ('shared',[(i,)*3 for i in range(3)]),
                                   ('independent',list(product(range(3),repeat=3)))]:
                rows=product(range(4),repeat=3) if replace else permutations(range(4),3)
                draws=[scores[list(b),list(q)].mean() for b in rows for q in schedules]
                self.assertAlmostEqual(np.mean(draws),scores.mean(),places=12)
                self.assertAlmostEqual(np.var(draws),sum(variances[name]),places=12)

    def test_two_components(self):
        # Common date effects vanish under pair balance. No calendar variation
        # means all 3 estimators coincide.
        x=np.tile(np.arange(3.),(10,1))
        vs=exact_variances(x,3)
        self.assertAlmostEqual(sum(vs['balanced']),0)
        self.assertAlmostEqual(sum(vs['shared']),3*sum(vs['independent']))
        x=np.tile(np.arange(10.)[:,None],(1,3))
        vb=exact_variances(x,3)
        self.assertAlmostEqual(sum(vb['shared']),sum(vb['independent']))
        self.assertAlmostEqual(sum(vb['shared']),sum(vb['balanced']))

    def test_panel(self):
        p,dates=read_panel(ROOT/'data')
        self.assertEqual(p.shape,(84,9,9))
        self.assertTrue(np.allclose(p.swapaxes(1,2),p))
        target=p.sum(axis=(1,2))/72
        for k in REPEATS:
            _,x=all_scores(p,k)
            np.testing.assert_allclose(x.mean(axis=1),target)
            rows=make_blocks(k)
            scores=np.array([p[:,list(b)][:,:,list(b)].sum(axis=(1,2))/(k*(k-1)) for b in rows])
            np.testing.assert_allclose(scores.mean(axis=0),target)

    def test_matched_calendar(self):
        c=cycles()
        self.assertEqual(len(c),20160)
        self.assertEqual(len(set(map(tuple,np.sort(c,axis=1)))),20160)
        w=probabilities(c)
        edges=np.zeros((36,9))
        for idx,pair in enumerate(combinations(range(9),2)):
            edges[idx,list(pair)]=1
        np.testing.assert_allclose(w@edges,2/9)
        np.testing.assert_allclose(w.mean(axis=0),1/36)
        # A purely additive date signal has zero calendar variance.
        signal=edges@np.arange(9.)
        self.assertAlmostEqual(sum(daily_risk(np.tile(signal,(84,1)),c)),0.0)

    def test_census(self):
        p,_=read_panel(ROOT/'data')
        _,x=all_scores(p,9)
        for v in exact_variances(x,len(p)).values():
            self.assertAlmostEqual(sum(v),0,places=12)

if __name__=='__main__':
    unittest.main()
