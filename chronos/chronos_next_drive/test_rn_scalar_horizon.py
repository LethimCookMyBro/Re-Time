import math
import unittest

from rn_scalar_horizon import solve


class RnScalarHorizonTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.coarse = solve(.05)
        cls.medium = solve(.025)

    def test_rn_blank_and_input_guard(self):
        blank = solve(.05, amp=0.)
        self.assertGreater(blank["seed_radar_elapsed"], 0.)
        for branch in blank["branches"].values():
            self.assertEqual(branch["affine_loading"], 0.)
            self.assertEqual(branch["absorbed_mass"], 0.)
            for row in branch["radar"]:
                self.assertEqual(row["proper_elapsed"], blank["seed_radar_elapsed"])
        with self.assertRaises(ValueError):
            solve(.05, amp=float("nan"))

    def test_disjoint_preparation_and_horizon_bilinear_budget(self):
        row = self.medium
        plus, minus, ref, sig = (row["branches"][k] for k in ("plus", "minus", "reference", "signal"))
        self.assertEqual(row["initial_pointwise_energy_density_difference"], 0.)
        self.assertEqual(plus["initial_energy"], minus["initial_energy"])
        self.assertAlmostEqual(ref["initial_energy"], sig["initial_energy"], places=14)
        for key in ("affine_loading", "absorbed_mass"):
            self.assertGreater(minus[key], plus[key])
            self.assertGreater(plus[key], 0.)
            self.assertTrue(math.isclose(plus[key]+minus[key], 2*(ref[key]+sig[key]), rel_tol=1e-12))
        self.assertLess(row["max_branch_flux_difference_before_t2"], 1e-14)

    def test_phase_ranking_reverses_on_finite_clock_and_refines(self):
        for row in (self.coarse, self.medium):
            plus, minus = (row["branches"][k] for k in ("plus", "minus"))
            p, m = plus["radar"][2], minus["radar"][2]
            self.assertEqual(p["v_emit"], 11.)
            self.assertGreater(p["proper_elapsed"], m["proper_elapsed"])
            self.assertGreater(m["proper_elapsed"], row["seed_radar_elapsed"])
            self.assertLess(plus["affine_loading"], minus["affine_loading"])
            self.assertLess(p["clock_term"], 0.)
        for key in ("cut_mass_flux_relative_residual", "cut_phase_mass_flux_residual",
                    "outer_energy_relative_residual", "relative_field_gradient_residual"):
            self.assertLess(self.medium[key], self.coarse[key]/2)
