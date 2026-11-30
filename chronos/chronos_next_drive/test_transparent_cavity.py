import math
import unittest

from transparent_cavity import determinant, flat_motional_fraction, material_eos, solve


class TransmittingCavityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.coarse = solve(8.)
        cls.fine = solve(8., .0025, 216)

    def test_state_pressure_and_surface_energy_are_distinct(self):
        J, ep, e = determinant(140.)
        self.assertLess(J, math.pi**2)
        self.assertLess(ep, 0.)
        self.assertAlmostEqual(e, -J/(24*math.pi)+140*ep, delta=1e-11)
        slope = (determinant(140.01)[2]-determinant(139.99)[2])/.02
        self.assertAlmostEqual(slope, ep, delta=1e-11)
        self.assertAlmostEqual(determinant(1e9)[0], determinant(None)[0], delta=1e-6)

    def test_static_match_with_fixed_eos_and_polarized_exterior(self):
        r = self.fine
        self.assertEqual(r['status'], 'STATIC_MATCH')
        self.assertGreater(r['total_DEC_margin'], .08)
        self.assertGreater(r['material_DEC_margin'], .012)
        self.assertLess(r['sigma_interaction'], 0.)
        self.assertGreater(r['sigma_anomaly'], 0.)
        self.assertAlmostEqual(r['pressure'], material_eos()[2]*r['sigma_material'], delta=1e-9)
        for k in ('mass_jump_residual', 'normal_force_residual', 'max_interior_constraint_error',
                  'determinant_energy_residual', 'determinant_pressure_residual'):
            self.assertAlmostEqual(r[k], 0., delta=2e-10, msg=k)
        self.assertNotAlmostEqual(r['station_mass'], r['mass_at_4096'], delta=.05)
        self.assertAlmostEqual(r['mass_at_256'], r['mass_at_4096'], delta=2e-5)
        self.assertAlmostEqual(r['station_echo'], self.coarse['station_echo'], delta=1e-5)
        self.assertGreater(r['station_echo'], 2*r['wall_optical_time'])

    def test_purported_dust_cannot_supply_the_wall_jump(self):
        r = self.fine
        R, g, z = r['R'], .8, r['z']
        da, db = r['a_out']-r['a_in'], r['b_in']-r['b_out']
        aa, bb = (r['a_out']+r['a_in'])/2, (r['b_out']+r['b_in'])/2
        real_jump = 2*(R*bb+g*aa)*da-2*(bb+R*aa)*db
        self.assertAlmostEqual(real_jump, g*z*z, delta=3e-13)
        self.assertLess(-2*db*aa*(R*R-g)/R, 0.)  # Would be the jump at P=0.

    def test_finite_reflection_does_not_pass_isolated_motional_screen(self):
        self.assertGreater(self.fine['flat_band_to_total_wall_mass'], 4.6)
        self.assertGreater(self.fine['G_flat_full_induced_mass'],
                           self.fine['G_flat_band_induced_mass_exact'])
        self.assertGreater(self.fine['G_flat_band_induced_mass_exact'] /
                           self.fine['G_surface_rest_energy'], 15.8)
        n = 10000
        u = [(j+.5)/n for j in range(n)]
        direct = 4/(math.pi*n)*sum((1-t)*(math.atan(2*t)-math.atan(t/2)) for t in u)
        self.assertAlmostEqual(flat_motional_fraction(2)-flat_motional_fraction(.5), direct, delta=1e-8)
        self.assertEqual(solve(4.)['status'], 'NO_BRACKET')
        for args in ((0.,), (8., 0.)):
            with self.assertRaises(ValueError):
                solve(*args)
