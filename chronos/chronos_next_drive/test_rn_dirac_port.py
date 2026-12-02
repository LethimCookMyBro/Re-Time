import math
import unittest

import numpy as np

from magnetic_return import prepare
from rn_dirac_port import finite_load,profile,spherical_modes
from spherical_clock_gate import opening_support,radial_nec_margin


class SphericalPortTest(unittest.TestCase):
    def test_constant_barrier_exact(self):
        lam=np.array([2.,4.]); ds=np.array([.2,.3,.2]); h=.75
        for E in (0.,.4,.8j,-.5):
            w=E*h
            p=np.sqrt(lam**2-w**2)
            a=np.cosh(p*.7)-1j*w*np.sinh(p*.7)/p
            r,t,logs,bound=finite_load(lam,E,ds,h*ds)
            np.testing.assert_allclose(t,1/a,rtol=3e-15)
            np.testing.assert_allclose(r,lam*np.sinh(p*.7)/(p*a),rtol=3e-15)
            self.assertTrue(np.all(logs<=bound+1e-14))
            if not complex(E).imag:
                np.testing.assert_allclose(abs(r)**2+abs(t)**2,1,atol=3e-15)

    def test_noncommuting_transfer_independent_product(self):
        ds=np.array([.22,.43,.22]); dx=np.array([.31,.12,.31]); E=.73; lam=2.1
        t=np.eye(2,dtype=complex)
        for h,l in zip(ds,dx):
            M=np.array([[1j*E*l,lam*h],[lam*h,-1j*E*l]])
            x=np.sqrt((lam*h)**2-(E*l)**2)
            t=(np.cosh(x)*np.eye(2)+np.sinh(x)/x*M)@t
        r,u,_,_=finite_load([lam],E,ds,dx)
        np.testing.assert_allclose([r[0],u[0]],[t[0,1]/t[1,1],1/t[1,1]],rtol=3e-15)

    def test_below_threshold_and_mirror_validation(self):
        for args in [([1.],1.,[1.],[1.]),([1.],-.1j,[1.],[1.]),
                     ([1.],.1,[1.,.9],[1.,1.]),([0.],0.,[1.],[1.])]:
            with self.assertRaises(ValueError):
                finite_load(*args)

    def test_cut_clock_and_analytic_zero_limit(self):
        a=1e-4; ell=8/math.pi
        p=profile(4.,a,ell,steps=32)
        angular=2*(math.log((p['rb']/a-1)/p['rho_m'])+math.asinh(p['rho0']))
        self.assertAlmostEqual(p['ds'].sum(),angular,places=13)
        self.assertAlmostEqual(p['optical_depth'],2*p['rn_one_way']+p['br_through'],places=14)
        self.assertGreater(p['optical_depth']+math.tanh(2),9.)
        r,t,_,_=finite_load([math.sqrt(17)],0.,p['ds'],p['dx'],p['max_h'])
        self.assertAlmostEqual(t[0].real*math.cosh(math.sqrt(17)*angular),1.,places=12)
        for bad in ((4.,.01,ell),(4.,a,ell,.00001)):
            with self.assertRaises(ValueError):
                profile(*bad)

    def test_round_monopole_overlap(self):
        m=[]
        for b in (3.,5.):
            p=prepare(16,3.5,96,16,b=b)
            q=spherical_modes(p);m.append(q)
            self.assertEqual(q['lam'][-1],math.sqrt(17))
            self.assertLess(abs(q['angular_grid_gap']/q['lam'][-1]-1),.004)
            np.testing.assert_allclose(q['V']@q['z'],0,atol=1e-15)
        self.assertGreater(m[1]['zero_mode_overlap'],m[0]['zero_mode_overlap'])
        self.assertLess(m[1]['monopole_gauge_error'],m[0]['monopole_gauge_error']/6)


class SphericalClockTest(unittest.TestCase):
    def test_defocusing_budget(self):
        self.assertAlmostEqual(opening_support(-.8,.8,1),1.6)
        self.assertAlmostEqual(opening_support(-.8,.8,.8),1.8)
        self.assertAlmostEqual(opening_support(-.8,.8,.5),2.4)
        self.assertLess(opening_support(1.,.9,1),0)
        for rate in (0,-1,math.nan):
            with self.assertRaises(ValueError):
                opening_support(-.8,.8,rate)

    def test_mixed_flux_cannot_be_discarded(self):
        self.assertEqual(radial_nec_margin(-.2,-.1,3.,0,0),0.)
        self.assertLess(radial_nec_margin(-.2,-.12,3.,0,0),0.)
        self.assertAlmostEqual(radial_nec_margin(0.,0.,1.,-.2,.1),0.)
        self.assertLess(radial_nec_margin(0.,0.,1.,0.,.1),0.)


if __name__=='__main__':
    unittest.main()
