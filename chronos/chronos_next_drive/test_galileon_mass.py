import math
import unittest

import numpy as np

from fgm_precursor_gate import rk4
from galileon_mass import L, first_conversion, large_gamma, log_multiplier, ramp_bounds, root


class GalileonMassTest(unittest.TestCase):
    def test_original_field_rk4_as_independent_oracle(self):
        a,eta,m,p,g=3.5,.3,.4,.9,1.2
        M=np.array([[1.,eta],[eta,0.]])
        D=np.diag([p*p,p*p+m*m])
        def rhs(u,y):
            return (-g*a*math.cos(u)*M-D/(4*g))@y
        y=np.eye(2)
        n=4000
        for i in range(n):
            y=rk4(rhs,i*L/n,y,L/n)
        top=float(np.max(np.linalg.eigvals(y)).real)
        self.assertAlmostEqual(log_multiplier(g,a,eta,m,p,n),math.log(top)-g*L,places=6)

    def test_commuting_limits(self):
        for eta,m in ((0.,.4),(.3,0.)):
            self.assertAlmostEqual(log_multiplier(15,4,eta,m,.5),-L*(15+.25/60))
            with self.assertRaises(ValueError):
                root(4,eta,m,.5)

    def test_threshold_and_finite_mass_root(self):
        a=math.pi/math.hypot(1,.6)
        for g in (.03,1.,10.,60.):
            self.assertLess(log_multiplier(g,a,.3,.4,0),0.)
        low=root(1.3*a,.3,.4,.9,2048)
        hi=root(1.1*a,.3,.4,.9,2048)
        small=root(1.3*a,.3,.1,.9,2048)
        self.assertGreater(min(hi,small),low)
        self.assertLess(abs(log_multiplier(low,1.3*a,.3,.4,.9,4096)),2e-5)
        self.assertAlmostEqual(root(3.,.5,1.,0.,4096),3.99372,places=5)

    def test_exact_k_perp_shift_and_asymptote(self):
        g=70.
        a=3.5
        x=log_multiplier(g,a,.3,.4,0,8192)
        self.assertAlmostEqual(log_multiplier(g,a,.3,.4,.9,8192)-x,-L*.81/(4*g),places=12)
        self.assertAlmostEqual(x,large_gamma(g,a,.3,.4,0),delta=.01)

    def test_first_conversion_is_not_the_full_green_function(self):
        self.assertEqual(first_conversion(-1.3,2.25,.3,.4),{})
        self.assertEqual(first_conversion(-1.3,3.5,.3,0),{})
        self.assertGreater(first_conversion(.5,2.25,.3,.4)[0],0.)
        self.assertGreater(first_conversion(-1.3,3.5,.3,.4)[1],0.)
        self.assertAlmostEqual(first_conversion(-1.3,3.5,.3,.8)[1],
                               4*first_conversion(-1.3,3.5,.3,.4)[1],places=14)

    def test_manufactured_ramp_can_remain_locally_hyperbolic(self):
        v=ramp_bounds(3.5,.3,80.)
        self.assertLess(v["n_contraction_upper"],-.1)
        self.assertLess(v["det_upper"],-.7)
        self.assertGreater(v["transverse_lower"],.7)
        self.assertGreater(ramp_bounds(3.5,.3,.1)["n_contraction_upper"],0.)


if __name__=="__main__":
    unittest.main()
