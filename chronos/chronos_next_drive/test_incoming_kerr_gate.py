import unittest
from math import cosh, pi

import numpy as np

from incoming_kerr_gate import (axis_factors, chiral_control, corner_run, diameter_bound,
                                endpoint_budget, inner_polar_reversal, komar_cap_fraction, trace)
from kerr_packet_gate import Kerr, gauss


class IncomingKerrGate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.k=Kerr(.8)
        cls.report=corner_run(cls.k,steps=200,n=48)

    def test_incoming_and_outgoing_faces_are_different(self):
        d=self.report
        self.assertAlmostEqual(d['cuts'][4]['v_spread'],.0164255602803,places=10)
        self.assertAlmostEqual(d['cuts'][6]['v_spread'],.2687627894495,places=10)
        self.assertAlmostEqual(d['cuts'][-1]['v_spread'],.3503608839492,places=10)
        o=d['outgoing_below_root']
        self.assertGreater(o[-1]['outgoing_v'],9.)
        self.assertGreater(o[-1]['outgoing_v']-o[-2]['outgoing_v'],3.)

    def test_true_normal_jacobi_axis_and_equator(self):
        k=self.k
        rf=self.report['target']
        b=np.linspace(0,pi/2,129)
        z=trace(k,rf,[k.rm,k.rp,3.],b,300)[-1]
        self.assertTrue(np.all(np.diff(z[0])>0))
        self.assertTrue(np.all(z[2]>0))
        self.assertAlmostEqual(z[2,0],axis_factors(k,rf,3.)[0],places=10)
        s=float(gauss(lambda r:k.a/np.sqrt(k.S(r)**2-k.a*k.a*k.delta(r)),rf,3.,128))
        self.assertAlmostEqual(z[2,-1],cosh(s),places=10)
        with self.assertRaises(ValueError):
            trace(k,rf,[3.,k.rp],b)

    def test_characteristic_optics_and_komar_conservation(self):
        for d in (self.report,corner_run(Kerr(.05),steps=210,n=64)):
            a=d['spin']
            self.assertLess(max(abs(q['angular_momentum']-a) for q in d['cuts']),2e-10)
            self.assertLess(max(q['raychaudhuri_error'] for q in d['cuts']),3e-11)
            self.assertLess(max(q['screen_error'] for q in d['cuts']),1e-10)
            self.assertLess(max(q['normal_error'] for q in d['cuts']),2e-11)
            self.assertLess(max(q['optical_eikonal_error'] for q in d['cuts']),1e-11)
        self.assertLess(self.report['target_polar_reversal']['negative_cap_fraction'],0.)
        k=Kerr(.999)
        self.assertEqual(inner_polar_reversal(k,.9*k.rm)['negative_cap_fraction'],0.)

    def test_graph_recut_does_not_round_the_inner_collar(self):
        for a in (.02,.05,.8,.999):
            k=Kerr(a)
            b=diameter_bound(k,.9*k.rm)
            self.assertLess(b['normalized_diameter_upper'],.956*pi)
        d=self.report['below_root_tilted_cut']
        self.assertLess(d['area_to_inner_area'],1.)
        self.assertLess(d['normalized_min_K_upper_bound'],-3.2)
        with self.assertRaises(ValueError):
            diameter_bound(self.k,self.k.rp)

    def test_endpoint_budget_rejects_affine_shortcut(self):
        v=endpoint_budget(2.,1.,1.,1.,0.)
        self.assertEqual(v['concavity_margin'],0.)
        self.assertEqual(v['shape_margin'],0.)
        self.assertLess(endpoint_budget(2.,1.,1.,.5,0.)['concavity_margin'],0.)
        self.assertLess(endpoint_budget(1.,2.,1.,1.,9.)['shape_margin'],0.)
        r=self.report['outer_budget']
        self.assertGreater(r['min_true_shape_margin'],0.)
        self.assertGreater(r['rejected_half_lengths'],10)

    def test_chiral_controls_charge_but_not_target_torsion(self):
        out=chiral_control(.15,-1,steps=200,n=56)
        reverse=chiral_control(.15,1,steps=200,n=56)
        standing=chiral_control(.15,0,steps=200,n=56)
        self.assertGreater(out['charge_over_8pi'],.05)
        self.assertAlmostEqual(out['charge_over_8pi'],-reverse['charge_over_8pi'],places=14)
        self.assertEqual(out['radius_end_equator'],reverse['radius_end_equator'])
        self.assertEqual(standing['charge_over_8pi'],0.)
        self.assertGreater(out['uniform_analytic_radius_lower'],1.5)
        k=Kerr(.05)
        self.assertGreater(komar_cap_fraction(k,.9*k.rm,3.),0.)
        with self.assertRaises(ValueError):
            chiral_control(.8)


if __name__ == '__main__':
    unittest.main()
