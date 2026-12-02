import unittest
from math import log, pi, sqrt

import numpy as np

from inner_cap_gate import (InnerCut, affine_cut_gate, cap_gates, closed_family_boost_limit,
                            closed_family_mode_floor, constant_frame_affine_zero, direct_negative_bound,
                            first_mass_zero, hawking_mass, prescribed_round_inverse_ratio,
                            reset_belt_test, reset_capacity, signed_inverse, standard_sign_test)


class InnerVertexCap(unittest.TestCase):
    cut=InnerCut()

    def test_exact_cut_mass_and_horizon_control(self):
        q=self.cut
        self.assertAlmostEqual(q.R,.04915572603448254,places=13)
        self.assertAlmostEqual(hawking_mass(q),-19.28713253710363,places=10)
        self.assertGreater(direct_negative_bound(q),220.)
        root=InnerCut(.05,1.)
        self.assertAlmostEqual(hawking_mass(root),sqrt(2*root.rm)/2,places=13)
        self.assertEqual(root.slope(0.),0.)
        with self.assertRaises(ValueError):
            InnerCut(.05,1.1)

    def test_very_narrow_nonnegative_mass_interval(self):
        q=first_mass_zero(.05)
        gap=q['radial_gap']
        self.assertAlmostEqual(gap,2.07663212864e-7,places=16)
        deficit=1-q['fraction']
        self.assertLess(hawking_mass(InnerCut(.05,1-1.5*deficit)),0.)
        self.assertGreater(hawking_mass(InnerCut(.05,1-.5*deficit)),0.)
        j=first_mass_zero(.002)
        self.assertLess(abs(j['radial_gap_scaled']-2/pi),.0012)

    def test_luminosity_load_and_finite_flat_collar(self):
        g=cap_gates(self.cut)
        self.assertAlmostEqual(g['cross_focusing_BF_lower'],1569.47188806234,places=7)
        self.assertAlmostEqual(g['B_lower_given_unit_slopes'],1280.3742909,places=5)
        self.assertAlmostEqual(g['eq_outgoing_slope'],.57501677085567,places=12)
        self.assertLess(g['flat_collar_radius_ratio_upper'],8.2e-12)
        self.assertGreater(g['flat_collar_radius_ratio_upper'],8.1e-12)
        # Terminal lapse/boost alone does not set the *ratio* to a regular tip slope.
        p0,pf=1.,g['eq_outgoing_slope']
        self.assertAlmostEqual(log(p0/pf),log((.32*p0)/(.32*pf)))

    def test_area_labels_and_signed_axial_inverse(self):
        z=np.linspace(-1,1,129)
        self.assertLess(max(abs(self.cut.area_label(self.cut.polar_label(z))-z)),1e-14)
        v=signed_inverse(self.cut,z)
        self.assertLess(max(abs(v['reduced_residual'])),1e-9)
        self.assertAlmostEqual(v['F'][64],16.76482876247,places=9)
        self.assertAlmostEqual(v['F'][-1],-.0248105528017,places=11)
        self.assertLess(v['F'].min(),-.52)
        self.assertTrue(np.all(v['positive']>0) and np.all(v['negative']>0))
        self.assertLess(max(abs(v['positive']-v['negative']-v['F'])),1e-12)
        self.assertEqual(v['north_plus'][0],0.)
        self.assertEqual(v['south_reverse'][-1],0.)

    def test_nonnegative_standard_temporal_controls_are_excluded(self):
        x=np.linspace(-1,1,2001)
        dual=standard_sign_test(self.cut)
        w=1+5*x*x
        self.assertGreaterEqual(min(w-5*abs(x)*(1-x*x)),dual['dual_min_weight']-1e-12)
        self.assertAlmostEqual(max(w+5*abs(x)*(1-x*x)),6.)
        self.assertLess(dual['weighted_target'],-.091)
        self.assertGreater(dual['reversed_weight_L1_lower'],.015)

    def test_log_capacity_excludes_closed_reference_sequences(self):
        q=reset_belt_test(self.cut)
        self.assertGreater(q['target_belt'],.96)
        self.assertLess(q['upper_any_closed_reference_sequence'],.15)
        self.assertLess(q['upper_round_only'],.003)
        self.assertEqual(float(reset_capacity(self.cut.R,1.)),0.)
        with self.assertRaises(ValueError):
            reset_capacity(self.cut.R,1.01)

    def test_constant_relative_boost_and_mode_number_gate(self):
        q=closed_family_boost_limit(self.cut)
        self.assertLess(q,.023)
        self.assertGreater(q,.02)
        v=reset_belt_test(self.cut,.6,96,q)
        self.assertAlmostEqual(v['upper_any_closed_reference_sequence'],v['target_belt'],places=9)
        for b,sign in ((q*.9,1),(q*1.1,-1)):
            v=reset_belt_test(self.cut,.6,96,b)
            self.assertGreater(sign*(v['upper_any_closed_reference_sequence']-v['target_belt']),0.)
        self.assertGreater(closed_family_mode_floor(self.cut),22000)

    def test_affine_cross_focusing_even_when_interior_is_not_untrapped(self):
        q=affine_cut_gate(self.cut)
        self.assertGreater(q['length_lower_times_boost'],60.)
        self.assertLess(q['length_upper_times_boost'],.09)
        a=constant_frame_affine_zero(.05)
        m=first_mass_zero(.05)
        self.assertLess(a['radial_gap'],m['radial_gap'])
        self.assertGreater(a['radial_gap'],.95*m['radial_gap'])
        middle=InnerCut(.05,(1+m['fraction'])/2)
        self.assertLess(affine_cut_gate(middle)['ratio'],1.)
        self.assertGreater(prescribed_round_inverse_ratio(middle),10.)


if __name__=='__main__':
    unittest.main()
