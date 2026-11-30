import math
import unittest

from fkz_finite_core import C, cap, quad, step
from fkz_product_source import (ZETA_ZERO, clamped_mode, product_stress,
                                product_zeta, screen, vacuum_coefficient)


class FKZProductSourceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = screen()

    def test_zeta_against_heat_coefficient_and_derivative(self):
        # R²=4, Ric²=2, Riem²=4 at k=1, and □R=0.
        heat = (5*4-2*2+2*4)/(360*16*math.pi**2)
        self.assertAlmostEqual(product_zeta(0)/heat, 1, places=13)
        h = 3e-6
        derivative = (product_zeta(h)-product_zeta(-h))/(2*h)
        self.assertAlmostEqual(-derivative/2, vacuum_coefficient(), places=12)
        self.assertAlmostEqual(vacuum_coefficient(), -.0004801270188281, places=15)

    def test_stress_scale_running_and_quadratic_cancellation(self):
        k = 3.5
        x, y = product_stress(k, k), product_stress(k, 5*k, .017)
        self.assertGreater(abs(y["rho_J_m3"]/x["rho_J_m3"]-1), 1)
        for field in ("rho_minus_p_transverse_J_m3", "trace_J_m3"):
            self.assertEqual(x[field], y[field])
        cancel = product_stress(k, 5*k, ZETA_ZERO*math.log(5))
        self.assertAlmostEqual(cancel["rho_J_m3"]/x["rho_J_m3"], 1, places=13)
        self.assertAlmostEqual(x["trace_J_m3"]/-x["rho_minus_p_transverse_J_m3"], 2)

    def test_clamped_sample_ratio(self):
        z = clamped_mode()
        ratio = math.cos(z)/math.cosh(z)
        self.assertAlmostEqual(math.sin(z)+ratio*math.sinh(z), 0, places=12)
        norm = quad(lambda x: (math.cos(z*x)-ratio*math.cosh(z*x))**2, -1, 1)
        second = quad(lambda x: z**4*(math.cos(z*x)+ratio*math.cosh(z*x))**2, -1, 1)
        self.assertAlmostEqual(second/norm, z**4, places=10)
        self.assertLess(second/norm, math.pi**4/3)

    def test_isotropic_spectral_upper(self):
        for w in (0.5000001, .6, 1., 2., 20.):
            m = .5
            pmax = math.sqrt(w*w-m*m)
            # Undo tanh suppression, then average across positive |parallel momentum|.
            lifted = quad(lambda p: (p*p+(w*w-p*p)/2)/(w*w), 0, pmax)/w
            self.assertAlmostEqual(lifted, pmax/w*(2/3-m*m/(6*w*w)), places=14)
            self.assertLess(lifted, 2/3)

    def test_gate_scaling_and_critical_window(self):
        x, y = self.data, screen(b=.02)
        self.assertAlmostEqual(y["state_independent_min_species_necessary"]/x["state_independent_min_species_necessary"], 4)
        self.assertGreater(x["state_independent_min_species_necessary"], 3e61)
        self.assertLess(x["single_scalar_critical_half_duration_s"], 2e-27)
        q_at_root = x["D_difference_cost_upper_J_m3"]*(x["sample_half_width_m"]/x["single_scalar_critical_half_width_m"])**4
        self.assertAlmostEqual((x["reference_D_J_m3"]-q_at_root)/x["required_D_J_m3"], 1)

    def test_invalid_parameters(self):
        for beta in (-.1, .1, float("inf")):
            with self.assertRaises(ValueError):
                screen(beta=beta)
        with self.assertRaises(ValueError):
            product_stress(1, 0)

    def test_cmc_curvature_bound_and_positive_density(self):
        for i in range(1001):
            _, first, second = step(i/1000)
            self.assertLessEqual(abs(first), 8)
            self.assertLessEqual(abs(second), 120)
        probe = self.data["separate_classical_cmc_scalar_probe"]
        kappa = probe["constant_K_expansion_per_m"]
        _, _, metric = cap(1, .01)
        for i in range(201):
            for theta in (0, math.pi/2):
                _, _, K, Q = metric(i/200, theta)
                R = 2*(K-Q.trace())
                self.assertGreaterEqual(R, probe["spatial_R_lower_per_m2"])
                pi2 = R+6*kappa**2
                self.assertGreater(pi2, 0)
                self.assertAlmostEqual((R+(3*kappa)**2-3*kappa**2)/pi2, 1)

    def test_cmc_guard_and_sourced_forward_timing(self):
        probe = self.data["separate_classical_cmc_scalar_probe"]
        kappa = probe["constant_K_expansion_per_m"]
        end = C*probe["expanding_cross_disc_transit_s"]
        scale = 1/(3*kappa)
        numeric = quad(lambda ct: (1+3*kappa*ct)**(-1/3), 0, end,
                       tuple(f*scale for f in (1, 10, 100) if f*scale < end))
        self.assertAlmostEqual(numeric, probe["cross_disc_axis_path_m"], places=11)
        self.assertEqual(probe["reflection_sphere_future_expansions_per_m"], [2*kappa]*2)
        self.assertTrue(probe["contracting_same_axis_transit_excluded"])
        self.assertLess(probe["expanding_cross_disc_frequency_received_over_emitted"], 1)
        wide = screen(a=1, b=.5)["separate_classical_cmc_scalar_probe"]
        self.assertFalse(wide["cross_disc_chart_clear"])
        self.assertIsNone(wide["expanding_cross_disc_transit_s"])

    def test_localizing_positive_matter_does_not_make_a_weak_exterior(self):
        p = self.data["separate_classical_cmc_scalar_probe"]
        end = p["asymptotically_flat_variant"]
        kappa, r0 = p["constant_K_expansion_per_m"], end["matter_matching_r0_m"]
        self.assertAlmostEqual(end["inner_match_compactness"], (kappa*r0)**2)
        self.assertGreater(end["vacuum_schwarzschild_radius_m"], end["matter_cutoff_r1_m"])
        self.assertGreater(end["vacuum_schwarzschild_radius_m"], r0*end["inner_match_compactness"])
        self.assertTrue(end["contracting_vacuum_separator_exists"])
        self.assertLess(max(end["contracting_match_future_expansions_per_m"]), 0)
