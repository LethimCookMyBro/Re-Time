import math
import unittest

import numpy as np
from numpy.polynomial import Legendre, Polynomial

from mmp_neutral_readout import addresses, arrive, encoded, kernels, moment, photon, scales


class NeutralReadout(unittest.TestCase):
    def test_spherical_projection_and_source(self):
        q=29
        j=(q-1)/2
        m=np.arange(q)-j
        c=addresses(q)
        x=Polynomial([0.,1.])
        self.assertTrue(np.allclose(moment(q,x),m/(j+1)))
        self.assertTrue(np.allclose(moment(q,Legendre.basis(2).convert(kind=Polynomial)),
                                    (3*m*m-j*(j+1))/((j+1)*(2*j+3))))
        self.assertLess(np.max(abs(m@c)),1.e-9)
        self.assertLess(np.max(abs(np.sum(c,axis=0))),1.e-10)
        self.assertTrue(np.allclose(c.T@c,np.eye(2)))

    def test_local_proca_residue_and_singlet_limit(self):
        q=85
        g=.2
        residue,high=photon(q,g,2)
        p=Legendre.basis(2).convert(kind=Polynomial)
        k2 = g*g*sum(moment(q,p)**2)*5/(4*math.pi**2)
        self.assertAlmostEqual(high**2,6+k2)
        self.assertAlmostEqual(residue,6/(6+k2))
        self.assertEqual(photon(q,g,0)[0],0.)

    def test_two_port_cancellation_and_open_link(self):
        c=np.array([[1.,1.],[-1.,1.],[0.,-2.]])
        c/=np.linalg.norm(c,axis=0)
        tau=np.array([1.,2.,4.])
        h=kernels(tau,c/math.sqrt(3),1.)
        f=np.array([1.,1.5,-.5,.1])
        self.assertGreater(np.linalg.norm(arrive(h,np.array([f,0*f]))),0.)
        u=encoded(h,f)
        self.assertTrue(np.allclose(arrive(h,u),0.,atol=1.e-14))
        self.assertTrue(np.allclose(arrive(np.zeros_like(h),u),0.))
        equal=kernels(np.full(3,2.),c/math.sqrt(3),1.)
        self.assertTrue(np.allclose(equal,0.))
        self.assertTrue(np.all(u[:,:1]==0))

    def test_constant_clock_shift_versus_drift(self):
        c=np.array([[1.,1.],[-1.,1.],[0.,-2.]])
        d=np.array([1.,2.,4.])
        w=.6
        h=lambda tau,w:np.exp(1j*w*tau)@c
        a=h(d,w)[::-1]*[1,-1]
        self.assertAlmostEqual(h(d+3,w)@a,0j)
        self.assertGreater(abs(h(d,w*1.02)@(a)),.006)

    def test_stationary_mmp_band_and_dressing(self):
        q=2**19
        s=scales(q,.3,.2,.95)
        self.assertLess(abs(s["stationary_residual"]),1.e-11)
        self.assertLess(s["orbit_per_ell"],.03)
        self.assertLess(s["magnetic_gap_ratio"],.05)
        self.assertLess(s["energy_fraction_32quanta"],.04)
        self.assertLess(s["photon_gap_ratio"],1.)
        farther=scales(2**27,.3,.2,.95)
        self.assertLess(farther["photon_gap_ratio"],.2)
        self.assertLess(farther["quadrupole_pole_residue"],farther["residue_ceiling_for_point2_gap"])


if __name__=="__main__":
    unittest.main()
