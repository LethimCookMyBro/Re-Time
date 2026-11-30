import math
import unittest

import numpy as np

from semiclassical_cavity import (barrier_derivative_at_zero, constraint, critical_radius,
                                  field, initial, integrate, sample, weak_limit)


class SemiclassicalCavityTest(unittest.TestCase):
    def test_critical_product_has_no_flare_and_no_finite_optical_wall(self):
        g=.1
        r=critical_radius(g)
        y=initial(g,r)
        k=y[3]
        self.assertAlmostEqual(k,1/r**2)
        self.assertAlmostEqual(field(g,y)[1],0.,places=13)
        with self.assertRaises(ValueError):
            integrate(g,r)

    def test_exact_near_band_barrier_on_zero_set(self):
        for g in (.001,.2):
            for r in (1.01,1.10,2/math.sqrt(3)):
                a=.02
                z=math.sqrt((1-1/r**2-(1.25*r**2+g)*a*a)/g)
                y=np.array([r,r*a/2,a,z,0.])
                self.assertAlmostEqual(constraint(g,y),0.)
                d=field(g,y)
                expected=barrier_derivative_at_zero(g,r,a)
                self.assertGreater(expected,0.)
                self.assertAlmostEqual(expected,y[1]*a+r*d[2]-2*d[1])

    def test_weak_near_extremal_cavity_flares_but_wall_fails_dec(self):
        w=weak_limit(1e-4,1.2)
        self.assertGreater(w["throat_flare_second"],0.)
        self.assertGreater(w["wall_barrier_r_a_minus_2b"],0.)
        self.assertFalse(w["matched"])
        self.assertAlmostEqual(w["actual_R_minus_Q_over_g"],w["leading_R_minus_Q_over_g"],delta=.01)

    def test_strong_formal_match_has_dec_and_complete_forward_echo(self):
        w=sample(.8,.01,.005)
        x=integrate(w["g_over_Q2"],w["r0_over_Q"],phase_steps=1200)
        self.assertTrue(w["matched"])
        self.assertTrue(w["positive_areal_slope"])
        self.assertGreater(w["wall_R_over_Q"],w["exterior_horizon_over_Q"])
        self.assertLess(abs(w["pressure_to_density"]),1.)
        self.assertLess(abs(w["normal_balance_residual"]),1e-10)
        self.assertGreater(w["two_walls_ANE_times_8piGQ"],0.)
        self.assertLess(w["complete_ANE_times_8piGQ"],0.)
        self.assertLess(abs(w["raychaudhuri_ANE_residual_times_8piGQ"]),1e-8)
        self.assertGreater(w["same_station_echo_proper_time_over_Q"],0.)
        self.assertAlmostEqual(x["wall_R_over_Q"],w["wall_R_over_Q"],places=7)
