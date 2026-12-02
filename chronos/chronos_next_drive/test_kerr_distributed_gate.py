import unittest
from math import pi

from inner_cap_gate import InnerCut, first_mass_zero
from kerr_distributed_gate import candidates, evolve, tail_floor


class DistributedKerr(unittest.TestCase):
    cut=InnerCut(.05,(1+first_mass_zero(.05)['fraction'])/2)

    def test_global_charge_bound_without_belt_profile(self):
        d=candidates(self.cut)
        self.assertAlmostEqual(d['net_charge'],8*pi*.05,places=13)
        self.assertGreater(d['weighted_analytic_net_floor'],22.2)
        self.assertGreater(d['weighted_exact_net_floor'],d['weighted_analytic_net_floor'])
        self.assertLess(d['analytic_net_floor'],d['weighted_analytic_net_floor'])
        self.assertLess(d['analytic_budget_upper'],6.2853)
        self.assertGreater(d['analytic_budget_upper'],d['budget'])

    def test_motion_across_latitudes_allowed_in_belt(self):
        d=candidates(self.cut)
        self.assertGreater(d['analytic_belt_floor'],340.)
        self.assertGreater(d['exact_belt_floor'],d['analytic_belt_floor'])
        self.assertGreater(d['belt_charge'],9*d['net_charge'])
        self.assertGreater(d['exact_axisym_tail_analytic_floor'],d['analytic_budget_upper'])

    def test_axial_transport_discount_only_reduces_the_floor(self):
        self.assertLess(tail_floor(10.,2.,.98,1.),tail_floor(10.,2.,.98))
        self.assertEqual(tail_floor(10.,2.,.98,100.),0.)
        with self.assertRaises(ValueError): tail_floor(1.,1.,1.)
        with self.assertRaises(ValueError): tail_floor(1.,0.,.8)

    def test_moving_base_trial_matches_net_but_not_cross_focusing(self):
        q=evolve(self.cut,nz=192,nt=192)
        self.assertAlmostEqual(q['spin'],.05,places=11)
        self.assertGreater(q['minimum_theta'],1.)
        self.assertLess(q['moment_error'],1e-7)
        self.assertGreater(q['total_action'],100)
        self.assertLess(q['fitted_budget'],7.)
        self.assertGreater(q['mean_expansion'],0.)
        self.assertLess(q['target_expansion'],0.)
        self.assertGreater(q['relative_axial_error'],.95)

    def test_shift_flip_preserves_optics_and_total_drive(self):
        a=evolve(self.cut,shift=.3,nz=128,nt=128)
        b=evolve(self.cut,shift=-.3,nz=128,nt=128)
        self.assertAlmostEqual(a['spin'],b['spin'],places=12)
        self.assertAlmostEqual(a['minimum_theta'],b['minimum_theta'],places=13)
        self.assertAlmostEqual(a['oscillatory_action'],b['oscillatory_action'],places=10)
        self.assertNotEqual(a['relative_axial_error'],b['relative_axial_error'])

    def test_horizon_and_invalid_trials_are_distinct(self):
        with self.assertRaises(ValueError): candidates(InnerCut(.05,1.))
        with self.assertRaises(ValueError): evolve(self.cut,amplitude=0.)
        with self.assertRaises(ValueError): evolve(self.cut,amplitude=.99)


if __name__=='__main__':
    unittest.main()
