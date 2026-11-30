import math
import unittest

from fkz_finite_core import quad

from smooth_null_overlap import NORM, benchmark, bump, during_pulse, echo, incoming


class SmoothNullOverlapTests(unittest.TestCase):
    def test_positive_normalized_symmetric_pulse_and_guard(self):
        self.assertEqual([bump(x) for x in (-1,0,1,2)],[0.,0.,0.,0.])
        self.assertAlmostEqual(quad(lambda x:x*bump(x)/NORM,0,1),.5,delta=1e-12)
        with self.assertRaises(ValueError):
            benchmark(.85)
        with self.assertRaises(ValueError):
            during_pulse(.4)
        with self.assertRaises(ValueError):
            echo(0.,.8,.3)

    def test_post_pulse_echo_against_null_and_timelike_integrals(self):
        case = benchmark(.4)
        a1,beta = case["a_at_pulse_end"],case["beta"]
        rec = case["mirror_scan"][1]
        def a(s): return a1-beta*(s-1)
        def area(s): return 2*a(s)**2-1
        s1 = rec["receive_coordinate"]
        dx = quad(lambda s:a(s)/area(s)**.75,1.,s1)
        dtau = quad(lambda s:a(s)/area(s)**.25,1.,s1)
        self.assertAlmostEqual(dx,2*rec["mirror_x"],delta=1e-9)
        self.assertAlmostEqual(dtau,rec["same_clock_elapsed"],delta=1e-9)
        self.assertGreater(dtau,0)
        self.assertGreater(case["focusing_coordinate"],s1)
        self.assertAlmostEqual(2*a(case["focusing_coordinate"])**2,1.,delta=1e-12)
        for miss in case["mirror_scan"][2:]:
            self.assertEqual(miss["status"],"NO_RETURN_BEFORE_FOCUS")
            self.assertIsNone(miss["same_clock_elapsed"])

    def test_vacuum_kasner_invariant_and_finite_aperture(self):
        case = benchmark(.45)
        self.assertAlmostEqual(case["kretschmann_at_vacuum_start"]*
                               case["vacuum_proper_time"]**4,64/27,delta=1e-12)
        self.assertLess(case["aperture_upper_using_numerics"],
                        case["aperture_upper_from_analytic_bounds"])
        self.assertLess(case["aperture_upper_from_analytic_bounds"],9.)
        self.assertLess(case["local_preparation_bound_at_t_minus_one"],13.)
        sphere = case["compact_strict_trapped_sphere"]
        self.assertGreater(sphere["min_both_coordinates"],1.)
        self.assertLess(sphere["expansion_upper_times_remaining_time"],0.)
        self.assertLess(sphere["spacelike_preparation_radius_upper"],14.)
        self.assertAlmostEqual(sphere["physical_radius"]/sphere["remaining_time"],7.)

    def test_pre_tail_scalar_singularity_and_numerical_refinement(self):
        coarse,fine = during_pulse(steps=128),during_pulse(steps=1024)
        h = fine["focusing_coordinate"]
        self.assertLess(h,1.)
        self.assertGreater(h,0.)
        self.assertTrue(fine["both_incident_profiles_nonzero_at_focus"])
        self.assertGreater(fine["limit_kretschmann_times_area_cubed"],0.)
        self.assertLess(fine["aperture_upper_from_analytic_bounds"],8.)
        self.assertLess(fine["local_preparation_bound_at_t_minus_one"],13.)
        self.assertAlmostEqual(h,coarse["focusing_coordinate"],delta=2e-8)
        self.assertAlmostEqual(fine["proper_time_from_first_contact"],
                               coarse["proper_time_from_first_contact"],delta=2e-8)
        check = incoming(.85,1024)
        self.assertAlmostEqual(check(h)[0],1/math.sqrt(2),delta=2e-13)
