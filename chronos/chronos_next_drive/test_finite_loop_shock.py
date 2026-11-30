import math
import unittest

from finite_loop_shock import annular_fraction, annular_seam, eg_scales, head_on, ribbon_holonomy, thresholds


class FiniteLoopShockTests(unittest.TestCase):
    def test_sharp_disjoint_threshold_and_point_cap_are_different(self):
        r=thresholds()
        a=r['best_disjoint_a']
        b,d,_=eg_scales(a)
        self.assertAlmostEqual(a+a*a+a**3,1.,delta=1e-13)
        self.assertAlmostEqual(b/2,d,delta=1e-13)
        self.assertAlmostEqual(1/d,2.5332213480613,delta=1e-12)
        self.assertAlmostEqual(r['point_impact_max_over_S'],.8047423425494,delta=1e-12)
        self.assertLess(2*r['point_impact_max_over_S'],2.)
        self.assertEqual(eg_scales(0.),(0.,1.,1.))

    def test_head_on_smooth_mass_and_candidate(self):
        for w in (.02,.1,.25):
            self.assertEqual(annular_fraction(0.,w),0.)
            self.assertAlmostEqual(annular_fraction(1.,w),.5,delta=1e-14)
            self.assertEqual(annular_fraction(2.,w),1.)
            r=head_on(w,2.)
            self.assertEqual(r['outer_seam_over_R'],2.)
            x=r['threshold_radius_over_R']
            self.assertAlmostEqual(r['threshold_for_circular_incoming_seam']*annular_fraction(x,w),
                                   x,delta=1e-13)
            self.assertGreater(x,1.)
            self.assertLess(r['threshold_for_circular_incoming_seam'],1+w)
        with self.assertRaises(ValueError):
            annular_fraction(1.,0.)

    def test_hyperbolic_transport_is_not_the_incoming_trapped_surface_test(self):
        yes=ribbon_holonomy(2.25,2.20,.02,.95,1.05)
        no=ribbon_holonomy(2.,2.20,.02,.95,1.05)
        self.assertTrue(yes['hyperbolic'])
        self.assertFalse(no['hyperbolic'])
        self.assertAlmostEqual(yes['lorentz_trace_2plus1'],(2-yes['kick_magnitude']**2)**2-1,delta=1e-12)
        self.assertLess(yes['lorentz_metric_error'],1e-12)
        self.assertTrue(yes['full_support_disk_excluded_by_point_impact_cap'])

    def test_smooth_disjoint_sources_match_both_eg_normal_derivatives(self):
        a=thresholds()['best_disjoint_a']
        rough=annular_seam(2.75,a,.02,128)
        fine=annular_seam(2.75,a,.02,512)
        other=annular_seam(2.75,a,.03,512)
        self.assertGreater(fine['support_gap_over_R'],.13)
        self.assertGreater(fine['containment_margin_over_R'],.065)
        self.assertLess(fine['max_source_disk_preimage_radius'],1.)
        self.assertLess(fine['max_normal_product_minus_four'],rough['max_normal_product_minus_four']/1e5)
        self.assertLess(other['max_normal_product_minus_four'],1e-9)
        self.assertEqual(fine['two_piece_surface_area_over_R2'],other['two_piece_surface_area_over_R2'])
        with self.assertRaises(ValueError):
            annular_seam(2.,a,.02)
