import math
import unittest

import numpy as np

from fkz_finite_core import C, cap, prescribed_loop, qei_gate, run, step


class FKZFiniteCoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = run()

    def test_flat_axis_and_collar(self):
        k, sol, geometry = cap(1, .01)
        f, B, K, Q = geometry(0, .3)
        self.assertEqual((f, B, K, Q.max()), (0, 1, 0, 0))
        for theta in np.linspace(0, 2*math.pi, 13):
            f, B, K, Q = geometry(.95, theta)
            self.assertAlmostEqual(B, 1+f/2*math.cos(2*theta))
            self.assertEqual(K, 0)
            self.assertLess(np.abs(Q).max(), 2e-7)
        self.assertAlmostEqual(sol(1)[1], 2, places=9)
        self.assertAlmostEqual(cap(1, .01, n=2000)[0], k, places=8)

    def test_plateau_and_energy(self):
        k, _, geometry = cap(1, .01)
        for x in (.4, .5, .6):
            _, B, K, Q = geometry(x, 1.2)
            self.assertEqual(B, 1)
            self.assertAlmostEqual(K, -(k/.01)**2, places=8)
            self.assertFalse(Q.any())
        d = self.data
        self.assertAlmostEqual(d["negative_proper_energy_J"]/d["negative_proper_energy_exact_J"], 1, places=8)
        self.assertLess(d["two_end_radial_ANEC_J_m2"], 0)
        self.assertLess(d["WEC_disk_upper_over_unit"], 0)
        gate = d["nonnegative_density_initial_data_same_spatial_disk"]
        self.assertTrue(gate["maximal_slice_excluded"])
        self.assertGreater(gate["necessary_sup_abs_trace_extrinsic_per_m"], 200)

    def test_maxwell_flux_and_clearance(self):
        p = self.data["unshifted_maxwell_cap"]
        self.assertAlmostEqual(p["fraction"], p["fraction_exact"], places=11)
        self.assertTrue(p["source_clear_of_mouth_at_t0"] and p["cap_wholly_on_B"] and p["cone_clear_of_core"])
        self.assertEqual(p["axial_E_y_bit0"], 0)
        self.assertEqual(p["axial_E_y_bit1"], -2)
        self.assertGreater(p["arrival_window_a_over_c"][0], 0)

    def test_holonomy_threshold_and_control(self):
        d = self.data["prescribed_guide"]
        threshold = d["threshold_ct_m"]
        for factor, sign in ((.99, 1), (1.01, -1)):
            self.assertGreater(sign*prescribed_loop(-.1, 100, factor*threshold)["interval_s"], 0)
        self.assertAlmostEqual(prescribed_loop(-.1, 100, threshold)["interval_s"], 0, places=15)
        self.assertAlmostEqual(self.data["zero_period_control"]["interval_s"]*C, 125)

    def test_conditional_qei_scales_not_a_source_claim(self):
        q1, q2 = qei_gate(2, .01), qei_gate(2, .02)
        self.assertAlmostEqual(q1["sample_ratio_dimensionless"], 429/10)
        self.assertAlmostEqual(q2["conditional_min_species"]/q1["conditional_min_species"], 4)
        self.assertLess(qei_gate(2, .01, reference_coefficient=1e3)["conditional_min_species"],
                        q1["conditional_min_species"])

    def test_invalid_geometry_or_sampler(self):
        with self.assertRaises(ValueError):
            cap(1, 1)
        with self.assertRaises(ValueError):
            qei_gate(2, .01, beta=.1)
        with self.assertRaises(ValueError):
            prescribed_loop(0, 1, 0, pace=.5)
        self.assertEqual(step(0), (0, 0, 0))
        self.assertEqual(step(1), (1, 0, 0))
