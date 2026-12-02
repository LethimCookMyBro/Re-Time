import unittest

from inner_cap_gate import InnerCut, first_mass_zero, hawking_mass
from kerr_packet_gate import Kerr
from kerr_shoulder_gate import (analytic_recut, boost_range_bounds, curvature_gate, equator_span, inner_neck,
                                natural_boost_gate, outgoing_recut, torsion_gate)


class KerrShoulder(unittest.TestCase):
    k=Kerr(.05)
    frac=(1+first_mass_zero(.05)['fraction'])/2
    rf=frac*k.rm
    cut=InnerCut(.05,frac)

    def test_terminal_cut_agrees_with_independent_integral(self):
        q=outgoing_recut(self.k,self.rf,self.rf,128)
        self.assertAlmostEqual(q['mass'],hawking_mass(self.cut),places=12)
        self.assertLess(q['max_ingoing'],0.)
        self.assertGreater(q['min_outgoing'],0.)

    def test_resolved_true_past_section_fails_under_dec(self):
        r=.9998*self.k.rm
        a=analytic_recut(self.k,self.rf,r)
        x=outgoing_recut(self.k,self.rf,r,64,32)
        y=outgoing_recut(self.k,self.rf,r,160,96)
        self.assertTrue(a['excluded'])
        self.assertGreater(a['lower_alpha'],1.191)
        self.assertLess(a['lower_alpha'],y['alpha'])
        self.assertLess(y['mass'],0.)
        self.assertLess(y['max_ingoing'],0.)
        self.assertLess(y['max_abs_h_theta'],a['upper_abs_h_theta'])
        self.assertAlmostEqual(x['mass'],y['mass'],places=10)

    def test_much_shorter_exact_overlap_is_not_rejected(self):
        r=.9999*self.k.rm
        q=outgoing_recut(self.k,self.rf,r,128)
        self.assertGreater(q['mass'],0.)
        self.assertFalse(analytic_recut(self.k,self.rf,r)['excluded'])
        with self.assertRaises(ValueError):
            outgoing_recut(self.k,self.k.rm,r)

    def test_weighted_witness_rejects_homothetic_kerr_path(self):
        q=curvature_gate(self.cut)
        self.assertLess(q['kerr_functional'],q['analytic_upper'])
        self.assertLess(q['analytic_upper'],-3.24)
        self.assertGreater(q['minimum_average'],.0079)
        self.assertGreater(q['minimum_reshaping'],3.24)
        self.assertGreater(q['round_control'],9.)

    def test_torsion_required_affine_slope(self):
        q=torsion_gate(self.cut)
        self.assertAlmostEqual(q['action'],148208.1791170913,places=5)
        self.assertAlmostEqual(q['affine_budget'],6.28450410297844,places=10)
        self.assertGreater(q['norm_slope_lower'],3.e6)
        with self.assertRaises(ValueError):
            torsion_gate(InnerCut())

    def test_equator_physical_normalization_kept_separate_from_chart(self):
        d=equator_span(self.k,.9998*self.k.rm,self.rf)
        self.assertGreater(d['killing_E1_affine'],0.)
        self.assertGreater(d['advanced_v'],100*d['killing_E1_affine'])
        self.assertEqual(equator_span(self.k,self.rf,self.rf)['advanced_v'],0.)

    def test_natural_constant_boost_fails_despite_positive_mass(self):
        q=natural_boost_gate(self.cut)
        self.assertGreater(q["affine_lower"],q["affine_upper"])
        self.assertAlmostEqual(q["minimum_angular_boost_range"],1.289186879,places=7)
        self.assertGreater(boost_range_bounds(self.cut,1.34)[0],1.)
        self.assertLess(boost_range_bounds(self.cut,1.36)[1],1.)

    def test_exact_future_inner_neck_amplifies_incoming_mismatch(self):
        q=inner_neck(self.k,.01)
        self.assertAlmostEqual(q["kappa"],-399.249843554,places=8)
        self.assertGreater(q["gain"],50.)
        self.assertEqual(inner_neck(self.k,0)["gain"],1.)
        with self.assertRaises(ValueError):
            inner_neck(self.k,-1.)


if __name__=='__main__':
    unittest.main()
