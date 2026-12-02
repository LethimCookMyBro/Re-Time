import unittest
from math import pi

from inner_cap_gate import InnerCut, first_mass_zero
from kerr_null_shoot import shoot, thin_limit_bounds


class KerrNullShoot(unittest.TestCase):
    cut=InnerCut(.05,(1+first_mass_zero(.05)['fraction'])/2)

    @classmethod
    def setUpClass(cls):
        cls.cap=shoot(cls.cut,1e-5,nz=256,nt=120,nphi=16)

    def test_computed_net_spin_disagrees_with_local_kerr_profile(self):
        r=self.cap
        self.assertAlmostEqual(r['spin_torsion'],self.cut.spin,places=7)
        self.assertAlmostEqual(r['spin_flux'],r['spin_torsion'],places=11)
        self.assertLess(r['radial_area_error'],1e-13)
        self.assertGreater(r['min_theta'],1.)
        self.assertLess(r['focusing_moment_error'],1e-8)
        self.assertGreater(r['target_phi_relative_error'],.99)

    def test_cross_focusing_catches_that_false_match(self):
        r=self.cap
        self.assertLess(abs(r['split_curvature_balance_error']),.005)
        self.assertGreater(r['integral_action'],5000.)
        self.assertLess(r['coexact_budget'],7.)
        self.assertGreater(r['integrated_theta_U'],10000.)
        self.assertLess(r['integrated_kerr_theta_U'],0.)
        self.assertLess(r['weighted_angular_average'],-3.)
        self.assertGreater(r['weighted_target_floor'],0.)
        self.assertLess(abs(r['weighted_balance_error']),.5)

    def test_nonround_flat_vertex_control(self):
        r=shoot(self.cut,.01,0.,nz=128,nt=40,winding=1)
        self.assertAlmostEqual(r['min_theta'],2.,places=10)
        self.assertAlmostEqual(r['integrated_theta_U'],-8*pi,places=10)
        self.assertAlmostEqual(r['integral_action'],0.,places=12)
        self.assertGreater(r['max_theta_U'],0.)

    def test_reflection_flips_torsion_not_optics_or_action(self):
        def chose(j):return shoot(self.cut,.01,.24,nz=96,nt=80,winding=80,handedness=j)
        a,b=chose(1),chose(-1)
        self.assertAlmostEqual(a['spin_torsion'],-b['spin_torsion'],places=11)
        self.assertGreater(a['spin_torsion'],0.)
        self.assertAlmostEqual(a['min_theta'],b['min_theta'],places=13)
        self.assertAlmostEqual(a['integral_action'],b['integral_action'],places=10)

    def test_thin_limit_fails_even_for_net_charge_only(self):
        r=thin_limit_bounds(self.cut)
        self.assertGreater(r['analytic_net_charge_floor'],80.)
        self.assertLess(r['analytic_net_charge_floor'],r['net_charge_floor'])
        self.assertAlmostEqual(r['full_axial_floor'],37052.0447793,places=3)
        self.assertGreater(r['analytic_net_charge_floor'],10*r['cross_focusing_ceiling'])

    def test_invalid_or_caustic_trials_do_not_pass(self):
        with self.assertRaises(ValueError): shoot(self.cut,1.,winding=1)
        with self.assertRaises(ValueError): shoot(self.cut,.05,1.,winding=1)


if __name__=='__main__':
    unittest.main()
