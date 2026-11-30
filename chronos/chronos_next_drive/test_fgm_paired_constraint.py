import unittest

from fgm_budget import Dihole
from fgm_paired_constraint import SEED, solve


class PairedConstraintTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.coarse=solve(.3)
        cls.fine=solve(.1)

    def test_exact_field_parity_and_legacy_optics(self):
        f,n,a=SEED.potentials(1.2,7.3)
        f2,n2,a2=SEED.potentials(1.2,-7.3)
        self.assertEqual(SEED.field(1.2,7.3),(f,n))
        self.assertAlmostEqual(f,f2)
        self.assertAlmostEqual(n,n2)
        self.assertNotEqual(a,0.)
        self.assertAlmostEqual(a,-a2)
        self.assertEqual(Dihole(1,6,1,.998).potentials(1.2,7.3)[2],0.)

    def test_positive_profile_and_paired_rod_flux(self):
        a=self.fine
        r=a["nonlinear"]
        self.assertGreater(r["min_u"],0.)
        self.assertGreater(r["far_collar_u_sample"],5e-4)
        self.assertGreater(a["marked_throat_area_fraction"],.008)
        self.assertGreater(r["mean_delta_H_north"],.002)
        self.assertEqual(r["mean_delta_H_north"],-r["mean_delta_H_south"])
        self.assertLess(a["newton_residual_relative"],1e-10)

    def test_lapse_green_identity_converges_independently_of_newton(self):
        for tag in ("linear","nonlinear"):
            fine=abs(self.fine[tag]["lapse_balance_relative_error"])
            coarse=abs(self.coarse[tag]["lapse_balance_relative_error"])
            self.assertLess(fine,.0002)
            self.assertLess(fine,coarse)
        self.assertAlmostEqual(self.fine["marked_throat_area_fraction"],
                               self.coarse["marked_throat_area_fraction"],delta=.0002)

    def test_small_mass_limit_and_positive_compensated_source(self):
        small=solve(.15,mass=.001)
        self.assertAlmostEqual(small["nonlinear"]["mean_marked_throat_u"]/.001,
                               small["linear"]["mean_marked_throat_u"],delta=3e-5)
        c=self.fine["positive_reservoir_redistribution"]
        self.assertGreater(c["max_abs_compact_delta_u"],0.)
        self.assertLess(c["min_proper_mass_cell_change"],0.)
        self.assertGreater(c["max_proper_mass_cell_change"],0.)
        self.assertGreater(c["min_density_cell_weight"],0.)
        self.assertEqual(c["max_seam_delta_u"],0.)
        self.assertEqual(c["max_outer_delta_u"],0.)
        self.assertLess(c["residual_relative"],1e-10)
        fixed=self.fine["equal_rest_mass_reservoir_redistribution"]
        self.assertGreater(fixed["max_abs_compact_delta_u"],0.)
        self.assertLess(abs(fixed["total_proper_mass_change"]),1e-15)
        self.assertGreater(fixed["min_density_cell_weight"],0.)
        self.assertEqual(fixed["max_seam_delta_u"],0.)
        self.assertEqual(fixed["max_outer_delta_u"],0.)
        self.assertLess(fixed["residual_relative"],1e-10)
        with self.assertRaises(ValueError):
            solve(.17)


if __name__ == "__main__":
    unittest.main()
