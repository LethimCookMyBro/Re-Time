import unittest

import numpy as np

from compensated_smooth_source import (
    M0, M1, SKIN, cap, invariants, layer, limits, match_integrated_trace,
    neck, required_stress, schwarz, sectional, switch,
)


class TraceSourceTests(unittest.TestCase):
    def test_flat_and_schwarzschild_tensors(self):
        r = np.array([5., 15., 45.])
        f, f1, f2 = schwarz(r, M1)
        q = sectional(r, f, f1, 2*f, 2*f1, 2*f2)
        R, C2, E4 = invariants(q)
        np.testing.assert_allclose(required_stress(q), 0., atol=1e-16)
        np.testing.assert_allclose(R, 0., atol=1e-16)
        np.testing.assert_allclose(C2, 48*M1**2/r**6, rtol=1e-13)
        np.testing.assert_allclose(E4, C2, rtol=1e-13)
        self.assertEqual(invariants(sectional(r[0],1.,0.,1.,0.,0.)), (0.,0.,0.))

    def test_independent_curvature_contractions_and_cap_density(self):
        t = np.linspace(.01,.99,81)
        for g in (cap(t,.2), neck(t,.2,5.)):
            a,b,c,d = sectional(*g)
            R,C2,E4 = invariants((a,b,c,d))
            rho,pr,pt = required_stress((a,b,c,d))
            K = 4*(a*a+2*b*b+2*c*c+d*d)
            Ric2 = (a+2*b)**2+(-a+2*c)**2+2*(-b+c+d)**2
            np.testing.assert_allclose(K-Ric2, 1.5*C2-.5*E4, rtol=1e-11, atol=1e-13)
            np.testing.assert_allclose(R, rho-pr-2*pt, rtol=1e-11, atol=1e-13)
        g = cap(t,.2)
        np.testing.assert_allclose(required_stress(sectional(*g))[0],
                                   -2*M1*switch(t)[2]/(.2*g[0]**2), atol=1e-16)
        self.assertEqual(cap(.5,.2)[0], SKIN)

    def test_euler_flux_and_israel_null_cost(self):
        for kind in ("cap","neck"):
            thin = layer(kind,.0002,384)
            for width in (.2,.0002):
                row = layer(kind,width)
                self.assertLess(abs(row["E4_residual"]),1e-10)
                self.assertLess(row["minimum_density_times_8piG"],0.)
                self.assertLess(row["minimum_radial_null_times_8piG"],0.)
            self.assertAlmostEqual(thin["integrated_R"]/limits()[kind]["integrated_R"],1.,places=4)
            self.assertAlmostEqual(thin["integrated_radial_null_times_8piG"]/
                                   limits()[kind]["radial_null_times_8piG"],1.,places=4)

    def test_tuning_matches_only_integrated_trace(self):
        c, n = (layer(kind,.05) for kind in ("cap","neck"))
        self.assertGreater(c["required_species_length2"]/n["required_species_length2"],2.)
        t = match_integrated_trace(.05)
        self.assertAlmostEqual(t["cap"]["required_species_length2"]/
                               t["neck"]["required_species_length2"],1.,places=11)
        for q in t.values():
            self.assertGreater(q["species_curvature_lower_bound"],100.)
            self.assertGreater(q["species_curvature_at_match"],q["species_curvature_lower_bound"])
            self.assertGreater(q["mixed_curvature_at_match"],100.)

    def test_photon_sphere_radius_cancels_leading_weyl_not_cost(self):
        q = layer("neck",.002,a=3*M0)
        thin = layer("neck",.0002,a=3*M0)
        self.assertAlmostEqual(thin["integrated_Weyl2"]/q["integrated_Weyl2"],.1,places=3)
        self.assertGreater(thin["species_curvature_at_match"],1e7)
        self.assertLess(thin["integrated_E4"],-.5)

    def test_invalid_layer_input_rejected(self):
        for args in (("wrong",.2),("cap",0),("neck",.1,5),("neck",.1,96,2*M0)):
            with self.assertRaises(ValueError):
                layer(*args)


if __name__ == "__main__":
    unittest.main()
