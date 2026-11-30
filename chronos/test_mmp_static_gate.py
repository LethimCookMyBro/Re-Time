import math
import unittest
import numpy as np
from mmp_static_gate import line_lengths, polyline_reference, stationary_root, evaluate

class MMPTests(unittest.TestCase):
    def test_straight_model_has_exact_floor(self):
        root,residual=stationary_root(np.ones(4),np.full(4,.5),0)
        self.assertAlmostEqual(root,1,12)
        self.assertAlmostEqual(residual,0,12)

    def test_direct_coordinates_agree(self):
        for x in (.2,1,1.8):
            val=line_lengths([x],96)[0]
            self.assertAlmostEqual(val,polyline_reference(x),delta=2e-4)
        self.assertAlmostEqual(line_lengths([1.999],96)[0],1,delta=.002)

    def test_root_increases_and_converges(self):
        a,b=evaluate(48),evaluate(96)
        self.assertAlmostEqual(a[0]['throat_over_d'],b[0]['throat_over_d'],places=6)
        self.assertAlmostEqual(b[0]['throat_over_d'],2.35,delta=.02)
        self.assertTrue(all(x['throat_over_d']<y['throat_over_d'] for x,y in zip(b,b[1:])))
        self.assertLess(max(abs(row['stationary_residual']) for row in b),1e-12)
        x,w=np.polynomial.legendre.leggauss(96); lengths=line_lengths(x+1,96)
        y,_=stationary_root(lengths,w,1e5)
        self.assertAlmostEqual(y/1e5,1,delta=.01)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            line_lengths([0],48)
        with self.assertRaises(ValueError):
            stationary_root(np.ones(2),np.ones(2),-1)

