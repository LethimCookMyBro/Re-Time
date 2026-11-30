import math
import unittest

from fkz_finite_core import quad
from polarized_annular_core import kasner, optical_power_integral, plateau_check, pulse_check, quadrupole_check


class PolarizedAnnularCoreTests(unittest.TestCase):
    def test_positive_finite_source_has_exact_vacuum_quadrupole(self):
        result = quadrupole_check()
        self.assertGreater(result["minimum_angular_density"],0.)
        self.assertLess(result["max_absolute_poisson_error"],1e-11)

    def test_impulsive_abel_and_kasner_calibrations(self):
        for s in (.25,.5,.75):
            # V_x = 1/((1-x) sqrt(x)) for the exact single-impulse trace.
            value = 2*math.sqrt(1-s)/math.pi*quad(
                lambda t: 1/(1-s*math.sin(t)**2),0.,math.pi/2)
            self.assertAlmostEqual(value,1.,delta=1e-13)
        for k in (0.,1.,2.,2.04):
            p = kasner(k)
            self.assertAlmostEqual(sum(p),1.,delta=1e-13)
            self.assertAlmostEqual(sum(i*i for i in p),1.,delta=1e-13)
            self.assertAlmostEqual(-16*math.prod(p),64*(k*k-1)**2/(k*k+3)**3,delta=1e-12)

    def test_smooth_aligned_and_opposite_signs_do_not_reach_flat_kasner(self):
        coarse,fine = pulse_check(steps=256),pulse_check(steps=1024)
        self.assertTrue(fine["both_pulses_off_at_central_focus"])
        for a,b in zip(coarse["spectral_samples"],fine["spectral_samples"]):
            self.assertGreater(b,1.)
            self.assertAlmostEqual(a,b,delta=4e-9)
        aligned,opposite = fine["polarity_cases"]
        self.assertGreater(aligned["k"],2.)
        self.assertEqual(opposite["k"],0.)
        self.assertGreater(aligned["optical_integrability_margin"],.25)
        self.assertAlmostEqual(opposite["scaled_kretschmann"],64/27,delta=1e-13)

    def test_plateau_regularizes_ideal_metric_but_does_not_bound_aperture(self):
        p=plateau_check(steps=512,nodes=48)
        rows=p["even_remainder_samples"]
        self.assertAlmostEqual(rows[-1]["W_minus_W0_over_F_squared"],
                               rows[-2]["W_minus_W0_over_F_squared"],delta=5e-4)
        self.assertEqual(p["exact_k_on_strip"],1)
        self.assertFalse(p["finite_hollow_certificate_at_regular_limit"])
        self.assertGreater(p["normalized_incoming_tide_at_x"][1]["h_over_W_squared"],0.)
        self.assertLess(p["normalized_incoming_tide_at_x"][-2]["h_over_W_squared"],0.)
        logs = [r["dY_lower"] for r in p["normalized_aperture_lower_bounds"]]
        self.assertAlmostEqual(logs[2]-logs[1],math.log(100),delta=1e-13)
        self.assertAlmostEqual(logs[1]-logs[0],math.log(100),delta=1e-13)
        self.assertIsNone(optical_power_integral(0.,.01,0.))
        near = p["detuned_aperture_power"][-1]
        self.assertGreater(near["full_integral"],1500.)
        self.assertLess(near["truncated_integral"],logs[-1])
        self.assertAlmostEqual(optical_power_integral(1e-8,.01,1e-12),logs[-1],delta=2e-10)
