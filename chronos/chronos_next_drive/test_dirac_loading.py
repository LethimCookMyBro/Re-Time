import math
import unittest

from dirac_loading import (ME, PLANCK_L, bound_mode, exposure, exposure_lower,
                           metric, min_lapse_radius_bound, minimum_tidal_pl,
                           passive_cap, stress_at_throat)


class TestDiracLoading(unittest.TestCase):
    def test_exposure_bound_and_mass_independent_cap(self):
        for gap in (1.,3.,1000.):
            self.assertAlmostEqual(exposure(gap,0.)/exposure_lower(gap,0.),1.,places=13)
            self.assertGreater(exposure(gap,1.),exposure_lower(gap,1.))
        for k in (0.,1.,10.):
            for mu in (.1,1.,100.):
                d = math.hypot(mu,1.)
                self.assertLess((1/(d+mu))/exposure(d,k),1/exposure(1.,k))
        self.assertLess(min_lapse_radius_bound(1.,2,1),2.52)

    def test_geometric_throat_sign_independent_of_mode(self):
        f,h0 = metric(0.)
        dx = 1e-4
        rxx = (1/metric(dx)[1]-2/h0+1/metric(-dx)[1])/dx**2
        rpp = f*f*rxx
        measured = 1-2*rpp/h0
        exact = stress_at_throat()["geometric_rho_times_8piG_R2"]
        self.assertAlmostEqual(measured,exact,delta=3e-6)
        self.assertLess(exact,-33.)

    def test_normalized_positive_frequency_anec_control(self):
        p = bound_mode(1600,1)
        self.assertAlmostEqual(p["omega"],111.88334,delta=2e-5)
        self.assertAlmostEqual(p["anec_radial_norm_1"],-3.592,delta=.004)
        self.assertLess(abs(p["pruefer_match_residual"]),1e-10)
        self.assertAlmostEqual(p["throat_D_over_S"]**2+p["throat_P_over_S"]**2,1.)

    def test_macro_capacity_not_improved_by_subplanck_tidal_field(self):
        r = 1/PLANCK_L
        self.assertLess(passive_cap(r,1.,2,1,ME),1.41e-44)
        self.assertLess(passive_cap(r,r,2,1,ME),1.68e-22)
        self.assertGreater(minimum_tidal_pl(r,2,1,ME),5.9e21)
