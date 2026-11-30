import unittest

import numpy as np

from fgm_angular_collar import (
    A, ALPHA, CUT, EV, K, RP, finite_cut, gauge_control, moments, nonlinear_monopole, optical,
    optical_affine, profile, rt, taps,
)
from fgm_rn_polar import coefficients, solve


class AngularCollarTest(unittest.TestCase):
    def test_two_positive_sources_equal_mass_history(self):
        a=taps([0,K,*EV])
        for t in np.linspace(A,CUT,101):
            common=profile(t,abs(a))
            delta=ALPHA*profile(t,a)
            self.assertGreaterEqual(common-abs(delta),0)
        self.assertAlmostEqual(moments(CUT,abs(a),[0.])[0],1.)
        self.assertEqual(optical(A,a)["theta"],0.)

    def test_optical_moments_are_not_rt_matching(self):
        a=taps([0,K])
        data=optical(CUT,a)
        self.assertLess(abs(data["theta"])+abs(data["log_area"]),1e-12)
        self.assertGreater(np.linalg.norm(rt(CUT,a)[0]),1.)
        self.assertLess(optical(CUT,abs(a))["theta"],-.3)

    def test_four_moment_reset_is_relative_and_needs_incident_em(self):
        a=taps([0,K,*EV])
        self.assertLess(np.max(abs(rt(CUT,a)[0])),2e-12)
        self.assertLess(abs(optical(CUT,a)["log_area"]),1e-12)
        self.assertGreater(abs(optical(3.5,a)["theta"]),.07)
        self.assertGreater(abs(finite_cut(3.5,a)["incoming_maxwell_coeff"]),.01)

    def test_positive_pulse_and_nonlinear_monopole(self):
        o=optical(CUT,[1.])
        self.assertLess(o["theta"],0.)
        self.assertLess(o["log_area"],0.)
        v1,v2=[nonlinear_monopole(eps,320) for eps in (1e-5,-1e-5)]
        self.assertAlmostEqual((v1-v2)/2e-5,RP*o["log_area"]/2,places=6)

    def test_finite_cut_and_nonzero_gauge_boundary(self):
        a=taps([0,K,*EV])
        out=finite_cut(3.5,a)
        self.assertLess(abs(out["residual"]),1e-12)
        self.assertGreater(abs(out["boundary"]),.01)
        b=gauge_control(optical_affine(A),optical_affine(CUT))
        self.assertLess(abs(b["sum"]),1e-12)
        self.assertGreater(abs(b["bulk"]),1.)

    def test_retarded_tail_is_not_the_rt_reset(self):
        a=taps([0,K,*EV])
        t,h,y,_,cuts=solve(a,129,reconstruct=True)
        self.assertEqual(np.max(abs(h[t<2.18])),0.)
        self.assertEqual(np.max(abs(y[-1])),0.)
        at_cut=[np.interp(CUT,t,h[:,i]) for i in (0,1)]
        np.testing.assert_allclose(at_cut,[.00186991,.00076588],rtol=2e-4,atol=0.)
        self.assertLess(max(abs(c["error"]) for c in cuts),3e-7)
        self.assertGreater(abs(cuts[1]["bulk"]),3e-4)

    def test_manufactured_master_and_charge_decoupling(self):
        a=taps([0,K,*EV])
        _,_,_,err,_=solve(a,129,manufactured=True,end=6.)
        self.assertLess(err,7e-7)
        _,h,_,_,_=solve(a,65,q=0.,end=6.)
        self.assertEqual(np.max(abs(h[:,1])),0.)
        v,s=coefficients(np.array([0.]),.8)
        np.testing.assert_allclose(v[0],6*np.eye(2),rtol=0,atol=1e-14)
        np.testing.assert_allclose(s[0],[.5,2/15],rtol=0,atol=1e-14)
        with self.assertRaises(ValueError):
            solve(a,129,q=1.)


if __name__=="__main__":
    unittest.main()
