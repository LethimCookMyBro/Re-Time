import unittest

from fgm_collar_window import FAR_R, NEAR_K, RP, near_clock_scan, shell_ratio, solve, support_threshold


class FgmCollarWindowTest(unittest.TestCase):
    def test_common_precursor_and_blank_clock(self):
        w = solve(epsilon=0.,offset=FAR_R-RP)
        self.assertEqual(w["baseline"],w["driven"])
        self.assertEqual(w["proper_time_difference"],0.)
        self.assertGreater(w["baseline"]["elapsed_proper_time"],0.)
        with self.assertRaises(ValueError):
            solve(offset=float("nan"))

    def test_two_prepaid_receivers_do_not_get_a_proper_time_advance(self):
        a,b = (solve(offset=1e-8*k/RP,step=.005) for k in NEAR_K)
        side = a["linear_peak_prefix_sample"]
        self.assertLess(side["affine_impulse_coefficient_times_L"],0.)
        self.assertLess(side["signed_radial_difference"],0.)
        for row in (a,b):
            self.assertTrue(row["driven"]["before_compensation"])
            self.assertEqual(row["baseline"]["samples"]["0.6"],row["driven"]["samples"]["0.6"])
            self.assertGreater(row["proper_time_difference"],0.)
        self.assertLess(b["advanced_time_difference"],0.)
        self.assertGreater(b["proper_clock_correction_to_seed_rate"],0.)
        self.assertGreater(near_clock_scan(n=8192)["outward_min_proper_time_coefficient"],.01)

    def test_finite_collar_refinement_and_weak_coupling_delay(self):
        vals = [solve(eta=eta,offset=FAR_R-RP,step=step,n=n)
                for eta,step,n in ((1e-8,.02,4096),(1e-8,.01,8192),(1e-10,.01,8192))]
        for row in vals:
            self.assertGreater(row["driven"]["q"],row["support_end_q"])
            self.assertGreater(row["proper_time_difference"],0.)
            self.assertAlmostEqual(row["advanced_time_difference"],row["weak_coupling_late_advanced_time_difference"],
                                   delta=1e-7)
        self.assertAlmostEqual(vals[0]["proper_time_difference"],vals[1]["proper_time_difference"],delta=2e-8)
        fixed = [solve(eta=eta,offset=FAR_R-RP,initial_offset=1e-6) for eta in (1e-6,1e-7)]
        for row in fixed:
            self.assertEqual(row["common_launch_offset"],1e-6)
            self.assertIsNone(row["weak_coupling_late_advanced_time_difference"])
        self.assertAlmostEqual(fixed[0]["proper_time_difference"]/fixed[1]["proper_time_difference"],10.,delta=.04)

    def test_static_same_charge_shell_necessary_dec_gap(self):
        r = support_threshold()
        self.assertAlmostEqual(shell_ratio(r-RP),1.)
        self.assertGreater(shell_ratio(r-RP,outer_excess=.001),1.)
        self.assertLess(shell_ratio(FAR_R-RP,outer_excess=.001),1.)
        self.assertGreater(shell_ratio(1e-10),1e9)
