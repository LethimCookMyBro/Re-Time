import math
import unittest

import numpy as np

from fgm_chiral import (ALPHA, KAPPA, RAMP, deck_energy, image_tail, local_state,
                        mesh, periodic_window, shell)
from fermion_forcing import quadrature


class FgmChiralTests(unittest.TestCase):
    def test_shell_conservation_and_both_null_maps(self):
        s=np.linspace(0,RAMP,501)
        for side in (False,True):
            v,a,bi,be,di,de,sigma,ratio,residual=shell(s,side)
            self.assertTrue(np.all(sigma>0))
            self.assertLess(max(abs(ratio)),.07878)
            self.assertLess(max(abs(residual)),1e-21)
            q_in=(be-v)/(bi-v)
            q_out=(be+v)/(bi+v)
            np.testing.assert_allclose(q_in*q_out,(be*be-v*v)/(bi*bi-v*v),rtol=2e-15)
            self.assertEqual(v[0],0)
            self.assertEqual(v[-1],0)

    def test_late_shift_same_in_two_chiral_maps_but_not_global_equivariance(self):
        for eps in (1,-1):
            _,end,phi=mesh(32,eps)
            self.assertAlmostEqual(phi,-.019246214569125,places=13)
            self.assertAlmostEqual(end[1],KAPPA*phi,places=14)
            # Inversion p(-1/U)=-1/p(U) forces the reciprocal derivative at 0^-.
            self.assertGreater(math.exp(-end[1]),1.004)
        self.assertGreater(ALPHA,0)

    def test_one_branch_anomaly_depends_on_affine_epoch(self):
        a=mesh(32,-1)
        x,y=local_state(a,-30),local_state(a,-18)
        self.assertAlmostEqual(x["schwarzian_over_abs_baseline"]/y["schwarzian_over_abs_baseline"],
                               math.exp(12),delta=1e-7)
        self.assertGreater(x["total_over_abs_baseline"],0)
        self.assertLess(y["total_over_abs_baseline"],0)
        self.assertLess(local_state(mesh(32,1),-6)["total_over_abs_baseline"],-1)
        for ray in (1,-1):
            for t in (-30,-18,-6,0,6):
                self.assertAlmostEqual(local_state(mesh(16,ray),t)["total_over_abs_baseline"],
                                       local_state(mesh(32,ray),t)["total_over_abs_baseline"],places=8)

    def test_half_can_gain_negative_ane_but_complete_deck_map_cannot(self):
        eps=.002
        plus,minus=deck_energy(eps),deck_energy(-eps)
        key="positive_half_change_over_own_baseline"
        self.assertLess(plus[key],0)
        self.assertGreater(minus[key],0)
        for z in (plus,minus):
            self.assertGreater(z["complete_change_over_own_baseline"],0)
            self.assertAlmostEqual(z["complete_change_over_own_baseline"],
                                   (z[key]+z["negative_half_change_over_own_baseline"])/2)
        self.assertAlmostEqual((plus[key]-minus[key])/(2*eps),
                               plus["analytic_first_variation_positive_half"],places=4)

    def test_mobius_equality_control_and_initial_normalization(self):
        q=np.linspace(0,2*math.pi,241)
        a=1.7
        d=np.cos(q/2)**2+a*a*np.sin(q/2)**2
        dp=(a*a-1)*np.sin(q)/2
        dpp=(a*a-1)*np.cos(q)/2
        sch=-dpp/d+.5*(dp/d)**2
        self.assertLess(np.max(np.abs((a/d)**2-1+2*sch)),3e-15)
        self.assertAlmostEqual(image_tail(-35),math.pi/4,places=14)
        self.assertAlmostEqual(image_tail(0),math.pi/8-.25,places=14)
        self.assertAlmostEqual(image_tail(20)*3*math.exp(60),1,places=14)

    def test_weighted_lower_bound_is_attained_by_the_flattening_map(self):
        z,w=quadrature(192)
        q=math.pi*(1+z)
        b=.6
        for n in (1,2,3):
            G=1+b*np.cos(n*q)
            Gp=-b*n*np.sin(n*q)
            Gpp=-b*n*n*np.cos(n*q)
            hp=math.sqrt(1-b*b)/G
            sch=-Gpp/G+.5*(Gp/G)**2
            self.assertAlmostEqual(math.pi*np.dot(w,G*(hp**2+2*sch))/(2*math.pi),
                                   periodic_window(n,b),places=12)


if __name__=="__main__":
    unittest.main()
