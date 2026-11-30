import math
import unittest

from finite_cone_gate import axial_vacuum, bonnor, kerr, orbit_identity, softened_core, twist_control


class FiniteConeGateTests(unittest.TestCase):
    def test_vacuum_ergoregion_does_not_need_timelike_stationary_killing_vector(self):
        for s in (-1,1):
            row = orbit_identity(kerr,(math.acosh(4/3),1.5),s,.00025)
            self.assertGreater(row['gtt'], 0.)
            self.assertGreater(row['axial_norm'], 0.)
            self.assertAlmostEqual(row['angle_ricci'], 0., delta=3e-7)

    def test_infinite_cylinder_has_wrong_boundaries_not_wrong_vacuum_curvature(self):
        # Keep both stencils above the eigenvector/second-derivative roundoff floor.
        coarse = orbit_identity(axial_vacuum,(4.,0.),-1,.008)
        fine = orbit_identity(axial_vacuum,(4.,0.),-1,.001)
        self.assertLess(fine['axial_norm'], 0.)
        self.assertGreater(-math.pi/2-fine['ray_angle'], .029)
        self.assertAlmostEqual(fine['null_ricci'], 0., delta=1e-7)
        self.assertLess(fine['absolute_residual'], coarse['absolute_residual']/8)

    def test_bonnor_affirmative_energy_density_does_not_check_its_singular_axis(self):
        r,z = .8,.2
        row = orbit_identity(bonnor,(r,z),-1,.0005)
        _, f, _ = bonnor((r,z))
        dust_density_8piG = (r*r+4*z*z)/(r*r+z*z)**4/f
        self.assertLess(row['axial_norm'], 0.)
        self.assertAlmostEqual(row['null_ricci'],dust_density_8piG*row['clock_ray_energy']**2,delta=1e-5)
        self.assertAlmostEqual(row['angle_ricci'],row['null_ricci'],delta=1e-5)

    def test_regularized_bonnor_requires_negative_null_energy_even_without_ctc(self):
        core = softened_core(.5)
        self.assertLess(core['axial_norm_at_stress_witness'],0.)
        row = orbit_identity(lambda x:bonnor(x,.5),(core['witness_r_over_m'],0.),-1,.0005)
        self.assertAlmostEqual(row['null_ricci'],core['null_ricci_min_unit_dust_energy']*
                               row['clock_ray_energy']**2,delta=1e-5)
        self.assertAlmostEqual(row['angle_ricci'],row['null_ricci'],delta=1e-5)
        other = softened_core(1.)
        self.assertLess(other['max_N_over_r'],1.)
        self.assertLess(other['null_ricci_min_unit_dust_energy'],0.)
        with self.assertRaises(ValueError):
            softened_core(0.)

    def test_noncircular_full_metric_has_positive_twist_square(self):
        self.assertAlmostEqual(twist_control()['full_ricci'],.37**2/2,delta=1e-11)
        self.assertEqual(twist_control(0.)['full_ricci'],0.)
