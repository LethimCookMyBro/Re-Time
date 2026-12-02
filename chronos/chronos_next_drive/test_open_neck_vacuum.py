import math
import unittest

import numpy as np

import open_neck_vacuum as v


class OpenNeckTests(unittest.TestCase):
    def test_step_propagation_and_flat_limits(self):
        p=np.array([0.,.2,2.])
        h=np.array([.25,.5,1.])
        direct=v.propagate(h,p,.7)
        np.testing.assert_allclose(direct,v.propagate(v.propagate(h,p,.4),p,.3),rtol=2e-15)
        np.testing.assert_allclose(v.propagate(p,p,.8),p)
        self.assertAlmostEqual(v.propagate(None,np.array([0.]),2.)[0],.5)

    def test_zero_energy_decaying_minimal_mode(self):
        lo,hi=v.impedances(np.array([0,1]),np.array([0.,.4]),1.,600,200.,0.)
        b,B=v.scattering_length(1.,8192,400.)
        self.assertLess(lo[0,0],1/B)
        self.assertGreater(hi[0,0],1/b)
        self.assertLess(hi[0,0]-lo[0,0],.025)
        self.assertTrue(np.all(lo<=hi) and np.all(lo>=0))

    def test_midpoint_wick_and_improvement_from_images(self):
        p,omega,R,L=.8,.49,.31,1.5
        q=R*math.exp(-2*p*L); a=(1-q*q)*p
        def dg(x,y):
            return (q*math.cosh(p*(x+y))+q*q*math.cosh(p*(x-y)))/a
        h=1e-3
        mixed=(dg(h,h)+dg(-h,-h)-dg(-h,h)-dg(h,-h))/(4*h*h)
        diag=(dg(h,h)+dg(-h,-h)-2*dg(0,0))/h**2
        for xi in (0.,1/6):
            computed=-omega**2*dg(0,0)+mixed-xi*diag
            expected=q*((1-4*xi)*p*p-omega**2-q*(p*p+omega**2))/a
            self.assertAlmostEqual(computed,expected,places=7)

    def test_actual_ends_not_dirichlet(self):
        minimal=v.evaluate(4.,1.,384,140,xi=0.)
        conformal=v.evaluate(4.,1.,384,140,xi=1/6)
        self.assertLess(minimal['null_upper'],0)
        self.assertGreater(conformal['null_lower'],0)
        for q in (minimal,conformal):
            self.assertLess(q['null_lower'],q['null_estimate'])
            self.assertGreater(q['null_upper'],q['null_estimate'])
        self.assertEqual(minimal['zero_reflection'],[-1.,-1.])
        self.assertGreater(conformal['zero_reflection'][0],0.)
        self.assertGreater(minimal['minimal_s_wave_estimate'],-1/(192*4**2))

    def test_massless_dirichlet_ceiling_and_effective_length(self):
        # Independent integral, exact unit reflection: 1+1 channel divided by 4 pi aÂ².
        x,w=np.polynomial.legendre.leggauss(80); z=(x+1)*15/8
        val=w@(-2*z/np.expm1(32*z))*15/8/(4*math.pi**2)
        self.assertAlmostEqual(val,-1/(192*8**2),places=13)
        q=v.evaluate(16.,1.,500,280,240.,xi=0.)
        b=sum(v.scattering_length(1.))/2
        self.assertLess(abs(q['null_estimate']*(-192)*(16+b)**2-1),.02)

    def test_br_reference_changes_the_radial_sign_test(self):
        q=v.evaluate(4.,1.,800,320,240.,xi=0.)
        near,far=(v.br_probe(q,D) for D in (5.,8.))
        self.assertGreater(near["contribution_bounds"][0],0.)
        self.assertLess(far["contribution_bounds"][1],0.)
        self.assertLess(near["critical_half_strip"][1],8.)
        with self.assertRaises(ValueError): v.br_probe(q,4.)

    def test_invalid_settings(self):
        for args in ((0.,1.),(1.,-4.),(1.,1.,8,100),(1.,1.,40,20,20.,.4)):
            with self.assertRaises(ValueError): v.evaluate(*args)


if __name__=="__main__":
    unittest.main()
