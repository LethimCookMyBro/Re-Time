import math
import unittest

import numpy as np

from retarded_receiver import budget_bound, bump, echo_kernel, exact_echo, interval, run, smeared_probe


class RetardedReceiverTests(unittest.TestCase):
    def test_kernel_positive_convex_extremal_to_neutral(self):
        for q in (0.,.8,1.):
            a=1+math.sqrt(1-q*q)+.02
            v,K,W,K2,dv,T,c=echo_kernel(1.,q,a,8.,128)
            self.assertTrue(np.all(K>=1/(8*c)))
            self.assertTrue(np.all(K2>0))
            self.assertTrue(np.all(W>0) and np.all(np.diff(W)<0))
            self.assertAlmostEqual(float(sum(dv)),T,places=10)
            self.assertTrue(np.all(v<T))
        with self.assertRaises(ValueError):
            echo_kernel(1.,.8,1.599,8.,12)

    def test_no_drive_no_effect_and_late_compensation_no_influence(self):
        m,q,a,b=1.,.8,2.,8.
        *_,T,c=echo_kernel(m,q,a,b,64)
        zero=lambda v:0.
        late=lambda v:bump(v,T+2,T+6)[2]/100
        y=exact_echo(m,q,a,b,1e-2,zero,1000)
        np.testing.assert_array_equal(y,exact_echo(m,q,a,b,1e-2,late,1000))
        self.assertAlmostEqual(float(y[-1]),c*T,places=8)

    def test_compensated_ane_and_proper_echo(self):
        d=run(n=192,steps=900)
        r,s,b=d["finite_receiver"],d["source"],d["finite_resource"]
        self.assertGreater(s["total_G_times_chiral_energy"],0)
        self.assertAlmostEqual(s["total_G_times_chiral_energy"],
                               s["independent_rk4_total_mass_change"],places=11)
        self.assertGreater(r["station_proper_echo"],s["certified_proper_echo_lower_bound_if_eta_under_one"])
        self.assertLess(r["exact_source_comparator_change"],-1e-6)
        self.assertLess(abs(r["linear_metric_change"]-r["exact_source_comparator_change"]),3e-8)
        self.assertGreater(r["linear_metric_change"],b["linear_change_lower_bound"])
        self.assertLess(r["rk4_refinement_abs_difference"],2e-8)
        self.assertTrue(.01 < b["linear_response_nonzero_root_if_bracketed"] < .02)

    def test_larger_pulse_can_delay_despite_negative_small_amplitude_slope(self):
        d=run(eps=.02,n=192,steps=900)
        r=d["finite_receiver"]
        self.assertLess(r["first_order_epsilon_slope"],0.)
        self.assertGreater(r["exact_source_comparator_change"],1e-6)

    def test_timing_sign_switches_for_weak_opposite_state_preparations(self):
        for e in (-.005,.005):
            d=run(eps=e,n=128,steps=600)
            diff=d["finite_receiver"]["exact_source_comparator_change"]
            self.assertLess(e*diff,0.)
            self.assertGreater(d["finite_receiver"]["station_proper_echo"],0.)
        with self.assertRaises(ValueError):
            run(eps=.07)

    def test_constant_kernel_relaxed_resource_matches_closed_form(self):
        # K=1, W=1-v on [0,1], lambda=1 gives integral K^2/(W+lambda)^2 = 1/2.
        v,w=interval(0.,1.,32)
        lower,lam=budget_bound(np.ones_like(v),1-v,w,.5)
        self.assertAlmostEqual(lam,1.,places=13)
        self.assertAlmostEqual(lower,-.5*(math.log(2)+.5),places=13)

    def test_declared_launch_smearing_produces_finite_stress_mean_and_sd(self):
        a=smeared_probe(1.,.8,2.,8.,.01,.01)
        b=smeared_probe(1.,.8,2.,8.,.01,.005)
        for row in (a,b):
            self.assertLess(row["line_QEI_lower_over_G_c"],row["mean_over_G_c"])
            self.assertLess(row["mean_over_G_c"],0.)
            self.assertGreater(row["prepared_induced_sd_over_G_sqrt_c"],0.)
        for key in ("prepared_induced_sd_over_G_sqrt_c","mean_over_G_c","line_QEI_lower_over_G_c"):
            self.assertLess(abs(a[key]/b[key]-1),.01)


if __name__ == "__main__":
    unittest.main()

