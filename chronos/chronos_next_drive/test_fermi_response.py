from __future__ import annotations

import math
import unittest

import numpy as np

from fermi_null import PUBLISHED, WIDE, profile
from fermi_response import Grid, coefficient, dot, projected_pulses
from maxwell_axis_gate import coefficients, core_rayleigh, negative_trial_radius


class ResponseTests(unittest.TestCase):
    def test_weight_matches_metric_and_flat(self):
        for a,b in (WIDE,PUBLISHED):
            for r,z in ((.125,0.),(1.,.2),(.3,.07),(1.8,0.),(1.72,.09)):
                x=profile(r,z)[0]
                D,_,axial,_,_,_=coefficients(r,x,a,b)
                got=coefficient(r,z,(a,b))
                self.assertAlmostEqual(got[0],D)
                self.assertAlmostEqual(got[1],axial/D**2)
        self.assertEqual(Grid(16,3.,None).crossing()["state"],"FLAT_NO_NEGATIVE_W")

    def test_grid_symmetry_and_flux(self):
        g=Grid(24,3.,WIDE)
        x=np.sin(2*g.r)*np.cos(g.z)
        y=np.cos(2*g.r)*np.sin(g.z)
        ax=g.diag*x-g.neighbors(x)
        ay=g.diag*y-g.neighbors(y)
        self.assertAlmostEqual(dot(x,ay),dot(y,ax),places=10)
        self.assertGreater(dot(x,ax),0.)
        u,it=g.solve(.8,g.mass*np.exp(-g.r-g.z))
        resid=(g.diag+.8**2*g.plus)*u-g.neighbors(u)-g.mass*np.exp(-g.r-g.z)
        self.assertLess(math.sqrt(dot(resid,resid)),1e-8)

    def test_finite_box_crossing_and_detector(self):
        m=Grid(28,3.2,WIDE).crossing()
        self.assertGreater(m["kappa_R_over_c"],1.)
        self.assertLess(m["kappa_R_over_c"],1.5)
        self.assertLess(m["eigen_eq_rel_residual"],1e-6)
        self.assertLess(m["dH_dk_mode"],0.)
        self.assertGreater(m["source_mode_overlap"],0.)
        self.assertGreater(m["detector_mode_overlap"],0.)
        self.assertGreater(m["response_residue"],0.)

    def test_projected_response_selection(self):
        b=projected_pulses(1.3,.2,(-2.,-1.,0.,1.,2.,3.))
        for v in b[:3]:
            self.assertEqual(v["zero_before_source_delta_Q"],0.)
            self.assertGreater(v["future_and_past_bounded_delta_Q"],0.)
        self.assertAlmostEqual(b[1]["future_and_past_bounded_delta_Q"]/b[0]["future_and_past_bounded_delta_Q"],
                               math.exp(1.3),places=12)
        self.assertGreater(abs(b[-1]["zero_before_source_delta_Q"]),
                           abs(b[-2]["zero_before_source_delta_Q"]))
        self.assertLess(b[-1]["future_and_past_bounded_delta_Q"],
                        b[-2]["future_and_past_bounded_delta_Q"])

    def test_maxwell_mixed_regular_through_null_axial_circle(self):
        a,b=WIDE
        for r in (.25,1.25,1.8):
            null=r/(r+a)
            for x in (0.,null-1e-6,null,null+1e-6,1.):
                D,gtt,lam,mu,h,k=coefficients(r,x,a,b)
                self.assertAlmostEqual(mu*mu-gtt*lam,D*D,places=14)
                self.assertAlmostEqual(lam*h,D+mu,places=14)
                self.assertAlmostEqual((D-mu)*k,lam,places=14)
                self.assertTrue(np.isfinite(h+k))
            self.assertAlmostEqual(coefficients(r,null,a,b)[5],0.,places=14)

    def test_maxwell_core_negative_directions(self):
        for a,b in (WIDE,PUBLISHED):
            for s in (.1,1.,50.,1000.):
                e=negative_trial_radius(s,b)
                self.assertLess(core_rayleigh(s,b,e),0.)
        with self.assertRaises(ValueError):
            core_rayleigh(1.,.4,1.)


if __name__=="__main__":
    unittest.main()

