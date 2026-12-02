import math
import unittest

import numpy as np

from moving_rn_overlap import angular_bound, chi, envelope, experiment, dressed_reference


class MovingOverlap(unittest.TestCase):
    def test_smooth_cap_and_cutoff_moment(self):
        np.testing.assert_array_equal(chi(np.array([-1.,0.,.5,1.,2.])),[0.,0.,.5,1.,1.])
        lo,hi=envelope()
        self.assertLess(lo,12.232);self.assertGreater(hi,12.232)
        self.assertLess(hi-lo,.2)

    def test_same_charge_different_mass_reverses_monopole(self):
        t=1/16; a=t**4
        ex, phase, rev=[experiment(a,t,i) for i in (0.,1.,1.25)]
        self.assertGreater(ex['swave_kick_per_epsilon'][0],.070)
        self.assertEqual(phase['static_gap'],0)
        self.assertLess(phase['swave_kick_per_epsilon'][1],.00041)
        self.assertLess(rev['swave_kick_per_epsilon'][1],-.039)
        self.assertAlmostEqual(phase['mass_minus_charge']/a**2,-.5,places=9)

    def test_actual_frequency_dependent_load_not_a_static_strip(self):
        a=(.125)**3
        for lam,off,reference in [(0.,1.,.03110108091509),(1.,0.,.000118448681559)]:
            lo,hi=experiment(a,.125,lam,off)['swave_kick_per_epsilon']
            self.assertLess(lo,reference);self.assertGreater(hi,reference)

    def test_active_mass_constraint_and_clock(self):
        a=.125**3; t=.125; q=experiment(a,t,1.)
        self.assertLess(q['required_active_Komar_mass'],q['komar_analytic_upper'])
        self.assertLess(q['komar_analytic_upper'],0)
        self.assertAlmostEqual(q['causal_crossing_minimum']*a,math.pi-2*t,places=13)
        self.assertEqual(q['required_moment_over_alpha2'],0)

    def test_angular_and_trace_gate_are_joint(self):
        t=1/64; a=t**4
        for off,eps in [(0.,4.639780754293e-7),(1.,4.892757274002e-7)]:
            q=experiment(a,t,0.,off)
            hi=q['all_mode_kick_upper_per_epsilon']
            self.assertGreater(hi,q['swave_kick_per_epsilon'][1])
            self.assertLess(hi*eps,.0067)
        q=experiment(a,t,1.)
        self.assertLess(q['all_mode_kick_upper_per_epsilon'],707)

    def test_dressed_local_equations_at_fixed_charge(self):
        q=dressed_reference()
        A,E=q['sphere_radius_fraction'],q['ads2_radius_fraction']
        source=1/(360*math.pi)
        self.assertAlmostEqual(2*A,4*A+source)
        self.assertAlmostEqual(-2*E,-4*A+source)
        self.assertAlmostEqual(q['scalar_curvature_times_charge2'],-4*source)
        self.assertAlmostEqual(q['integrated_RN_trace_rhs'],.00212206590789,places=12)

    def test_domain_and_not_every_parameter_is_ordered(self):
        for a,t,lam in [(1,.2,1.),(math.nan,.1,0.),(.001,1,0.),(.001,.12,-.1)]:
            with self.assertRaises(ValueError):experiment(a,t,lam)
        with self.assertRaises(ValueError):angular_bound(12,11)
        self.assertNotIn('all_mode_kick_upper_per_epsilon',experiment(.001,.12,1.25))
