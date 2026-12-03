"""Station-dependent domain front, geometry controls, and numerical derivatives."""
import unittest
from math import cos, log1p, pi, sin, sqrt

import numpy as np

from kerr_packet_gate import Kerr, gauss
from li_yu_causal_front import front_labels, polar_jacobian_floor, station_front


class LiYuCausalFront(unittest.TestCase):
    def test_schwarzschild_limit_and_exact_cut(self):
        for th in (0.,.6,pi/2,2.3,pi):
            out=station_front(0.,3.,6.,th)
            target=3+2*log1p(3/1)
            self.assertAlmostEqual(out["t"],target,places=14)
            self.assertAlmostEqual(out["tau"],sqrt(1-2/6)*target,places=14)
            self.assertEqual(out["dt_dtheta"],0.)
        labels=np.linspace(0,pi/2,7)
        for a,r0 in ((0.,3.),(.95,1.4)):
            out=front_labels(a,r0,r0,labels)
            np.testing.assert_array_equal(out["theta"],labels)
            np.testing.assert_array_equal(out["t"],0.)

    def test_pole_and_equator_match_direct_adm_quadrature(self):
        a,r0,r=.9,2.1,7.
        k=Kerr(a)
        out=front_labels(a,r0,r,[0.,pi/2],steps=256)
        pole=gauss(lambda x:k.S(x)/k.delta(x),r0,r)
        eq=gauss(lambda x:np.sqrt(x**4+a*a*x*x+2*a*a*x)/k.delta(x),r0,r)
        np.testing.assert_allclose(out["t"],[pole,eq],atol=2e-11,rtol=0)
        self.assertGreater(out["t"][0]-out["t"][1],0)
        self.assertLess(out["t"][0]-out["t"][1],a*a/2*(1/r0-1/r))

    def test_no_caustic_and_sign_of_angular_dependence(self):
        a,r0=.9999,1.021
        b=np.linspace(0,pi/2,65)
        for r in (1.04,2.7,30.):
            out=front_labels(a,r0,r,b,steps=224)
            self.assertGreater(np.min(out["polar_jac"]),polar_jacobian_floor(a,r0))
            self.assertGreater(np.min(np.diff(out["theta"])),0)
            self.assertLess(np.max(np.diff(out["t"])),0)
            self.assertLess(np.max(out["theta"]-b),2e-14)

    def test_eikonal_derivatives_at_fixed_receiver_angle(self):
        a,r0,r,th,h=.96,1.9,4.7,.79,2e-5
        k=Kerr(a)
        out=station_front(a,r0,r,th,steps=192)
        calc=lambda r,theta: station_front(a,r0,r,theta,steps=192)["t"]
        fd_th=(calc(r,th+h)-calc(r,th-h))/(2*h)
        fd_r=(calc(r+h,th)-calc(r-h,th))/(2*h)
        self.assertAlmostEqual(fd_th,out["dt_dtheta"],places=8)
        self.assertAlmostEqual(fd_r,out["dt_dr"],places=8)
        d=k.delta(r)
        A=k.S(r)**2-a*a*d*sin(th)**2
        self.assertAlmostEqual(d*out["dt_dr"]**2+out["dt_dtheta"]**2,A/d,places=12)

    def test_clock_labels_and_spin_reflection(self):
        a,r0,r,b=.94,1.5,5.,.6
        N=station_front(a,r0,r,b,clock="zamo")
        S=station_front(-a,r0,r,pi-b,clock="zamo")
        self.assertAlmostEqual(N["t"],S["t"],places=13)
        self.assertAlmostEqual(N["tau"],S["tau"],places=13)
        self.assertAlmostEqual(N["dt_dtheta"],-S["dt_dtheta"],places=13)
        self.assertAlmostEqual(N["omega"],-S["omega"],places=13)
        self.assertGreater(N["b"],b)
        self.assertLess(station_front(a,r0,r,b)["tau"],N["tau"])

    def test_guards_and_clock_in_ergoregion(self):
        with self.assertRaises(ValueError): station_front(.95,1.4,1.8,pi/2)
        with self.assertRaises(ValueError): station_front(.95,1.4,1.4,pi/2)
        with self.assertRaises(ValueError): front_labels(.95,1.3,3.,[.4])
        with self.assertRaises(ValueError): station_front(float("nan"),2,3.,.4)
        with self.assertRaises(ValueError): front_labels(.95,1.4,3.,[.4],steps=8)
        self.assertGreater(station_front(.95,1.4,1.8,pi/2,clock="zamo")["tau"],0.)

    def test_tiny_near_horizon_distance_is_resolved(self):
        a=.9999999
        k=Kerr(a)
        r0=k.rp+1e-8
        r=r0+2e-10
        out=front_labels(a,r0,r,[0.,pi/2])
        q=gauss(lambda x:k.S(x)/k.delta(x),r0,r)
        self.assertLess(abs(out["t"][0]/q-1),2e-8)
        self.assertGreater(out["t"][1],0.)


if __name__ == "__main__":
    unittest.main()
