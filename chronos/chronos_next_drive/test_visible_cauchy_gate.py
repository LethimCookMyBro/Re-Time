import unittest
from math import isclose, sqrt

import numpy as np

from visible_cauchy_gate import Intake, preloaded_shift, regular_echo, slit_echo, visible_front


class VisibleCauchyGateTests(unittest.TestCase):
    def test_c_infinity_profile_envelope_and_positive_dust(self):
        for shift in (-.02,0.,.02):
            p=Intake(.025,shift)
            v=np.linspace(0.,1.,257)
            m=np.array([p.mass(x) for x in v])
            self.assertTrue(np.all(m<=2*p.final*v))
            self.assertTrue(np.all(np.diff(m)>=0))
            self.assertEqual(p.mass(-1),0.)
            self.assertEqual(p.mass(2),p.final)

    def test_bracket_convergence_to_escaping_front(self):
        p=Intake()
        a=visible_front(p,eps=.1,steps=1400)
        b=visible_front(p,eps=.05,steps=2100)
        l,h=a["rk_seed_v_interval"]
        self.assertLess(l,b["v_hit"])
        self.assertLess(b["v_hit"],h)
        self.assertLess(b["analytic_seed_width"],a["analytic_seed_width"]/1000)
        self.assertGreater(a["r_at_v1"],2*p.final)
        self.assertLess(b["r_at_v1"],.5)
        self.assertGreater(b["v_hit"],1.)
        self.assertGreater(b["tau_hit"],0.)

    def test_station_crosses_with_positive_clock_rate(self):
        p=Intake()
        f=visible_front(p)
        g=visible_front(p,station=1.1,t0=-2.1)
        self.assertGreater(g["v_hit"],f["v_hit"])
        self.assertAlmostEqual(f["late_clock_redshift"],sqrt(.95),places=14)
        self.assertGreater(g["late_clock_redshift"],f["late_clock_redshift"])

    def test_uncut_forward_echo_is_after_domain_loss(self):
        p=Intake()
        echo=regular_echo(p,visible_front(p),.8)
        self.assertGreater(echo["send_after_front_proper"],0.)
        self.assertGreater(echo["return_after_send_proper"],.38)

    def test_fixed_surgery_geometric_return_outside_old_domain(self):
        p=Intake()
        q=slit_echo(p,visible_front(p))
        self.assertTrue(q["entire_bank_late_and_outside_old_domain"])
        self.assertGreater(q["read_after_front_proper"],0.)
        self.assertLess(q["read_after_front_proper"],q["send_after_front_proper"])
        self.assertAlmostEqual(q["return_minus_send_proper"],-.4*sqrt(.95),places=12)
        self.assertLess(q["sharp_station_infimum_proper"],q["return_minus_send_proper"])
        self.assertAlmostEqual(q["geometric_threshold_jump"],.3)

    def test_shift_requires_changed_initial_annulus_with_same_total_mass(self):
        v=preloaded_shift(Intake(),steps=768)
        self.assertGreater(v["cut_proper_difference"],v["lower_cut_proper_difference"])
        self.assertGreater(v["lower_cut_proper_difference"],0.)
        self.assertGreater(v["misner_sharp_mass_difference_at_v065"],0.)
        self.assertEqual(v["final_masses"][0],v["final_masses"][1])
        self.assertTrue(isclose(v["spatial_annulus_on_initial_slice"][0],2.55))

    def test_outside_proof_domain_rejected(self):
        with self.assertRaises(ValueError): Intake(.06)
        with self.assertRaises(ValueError): Intake(shift=float("nan"))
        with self.assertRaises(ValueError): visible_front(Intake(),station=.4)
        f=visible_front(Intake(),steps=100)
        with self.assertRaises(ValueError): regular_echo(Intake(),f,.01)
        with self.assertRaises(ValueError): slit_echo(Intake(),f,jump=.5)


if __name__=="__main__":
    unittest.main()
