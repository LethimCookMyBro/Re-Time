import math
import unittest

import numpy as np

from fermion_forcing import quadrature
from lll_local_meter import (contact_mean, first_half_overlap, maximum_contact_gradient,
                            pulse_moments, route_case, source_pair_variance_ratio)
from ori_access import dust_bound, flat_dust_gap, outgoing_rate, winding


class LocalMeterTests(unittest.TestCase):
    def test_contact_response_by_independent_integral(self):
        T,W=.5,.25
        x,w=quadrature(64)
        for d in (0.,.004,.05,.1,.2,.249):
            u=d+(W-d)*(1+x)/2
            g=np.sin(math.pi*u/W)**2
            f=math.pi/T*np.sin(2*math.pi*(u-d)/T)
            self.assertAlmostEqual(first_half_overlap(T,d),float((W-d)/2*w@(g*f)),places=13)
        self.assertEqual(first_half_overlap(T,W),0.)
        with self.assertRaises(ValueError):
            first_half_overlap(T,-.1)
        self.assertGreaterEqual(contact_mean(T,[.0,.05],[.25,.75]),first_half_overlap(T,.05))
        self.assertAlmostEqual(maximum_contact_gradient(T,.2),math.pi*math.sqrt(3)/(4*W),places=13)

    def test_smooth_pointer_cost_independent_benchmarks(self):
        P=math.pi+.15
        self.assertAlmostEqual(pulse_moments(.25,P)["v_upper"],.2743244278869,places=12)
        row=route_case(.5,P,0.,1.)
        s=row["mean_optimal"]
        self.assertAlmostEqual(s["total_field_energy_times_ell"],134.76622139645,places=8)
        self.assertAlmostEqual(s["one_meter_added_field_energy_times_ell"]*s["imprecision_variance"],
                               math.pi**2/(2*.25*16),places=14)
        self.assertEqual(row["signal_meter_energy_cross_fraction_upper"],0.)
        self.assertGreater(s["sufficient_cap_times_ell_for_1pct_energy_tail"],
                           row["sufficient_cap_optimal"]["sufficient_cap_times_ell_for_1pct_energy_tail"])

    def test_finite_period_pair_correlation_and_tail(self):
        P=math.pi+.15
        short=source_pair_variance_ratio(.5,.06,P,8192)
        fine=source_pair_variance_ratio(.5,.06,P,32768)
        self.assertGreater(short,fine)
        self.assertLess(short-fine,1e-4)
        self.assertGreaterEqual(short,.5)
        self.assertLess(short,4*pulse_moments(.5,P)["energy_variance_per_energy_upper"])

    def test_mean_and_energy_tail_are_different_gates(self):
        P=math.pi+.15
        perfect=route_case(.5,P,0.,1.)
        impaired=route_case(.5,P,.05,.7)
        self.assertTrue(perfect["mean_inside_selected_cut_energy_cap"])
        self.assertFalse(perfect["combined_1pct_energy_screen_certified"])
        self.assertGreater(impaired["mean_optimal"]["total_field_energy_times_ell"],impaired["cut_cap_times_ell"])
        self.assertTrue(route_case(.5,P,0.,1.,q=262144)["combined_1pct_energy_screen_certified"])
        self.assertFalse(route_case(.5,P,.05,.7,q=262144)["combined_1pct_energy_screen_certified"])
        self.assertEqual(route_case(.5,P,.08,1.)["state"],"guard_shorter_than_delay_bound")
        self.assertEqual(route_case(.5,P,.25,1.,guard=.3)["state"],"no_nonzero_worst_case_mean_before_gate_end")


class OriAccessTests(unittest.TestCase):
    def test_period_energy_and_trapping_limits(self):
        x=dust_bound()
        d,A=x["minimizer_of_relaxed_bound_delta"],x["theta2_strict_lower_bound"]
        self.assertAlmostEqual((A+d)*2*math.sinh(d/2)**2,A,places=10)
        self.assertAlmostEqual(x["period_over_4mu_strict_lower_bound"],39.160637298940,places=10)
        C=x["initial_compactness_2M_over_R1_strict_lower_bound"]
        self.assertAlmostEqual(C,30.692673545713,places=10)
        for delta in (.3,.8,1.16395,1.6,2.,3.):
            alpha=max(A+delta,A/(2*math.sinh(delta/2)**2))
            self.assertGreater((alpha+A+delta)**2/3,C)
        for E in (0.,1.,100.):
            self.assertLess(outgoing_rate(2.,3.,E),0.)
            self.assertEqual(outgoing_rate(2.,4.,E),0.)
            self.assertGreater(outgoing_rate(2.,5.,E),0.)

    def test_winding_resolves_many_turns_without_fake_crossing(self):
        x0=math.log(.1)
        L=dust_bound()["period_over_4mu_strict_lower_bound"]
        for n in (1,2,10,30):
            y,omega=winding(x0,L,n)
            self.assertLess(y,x0)
            self.assertAlmostEqual(y+math.exp(y),x0+math.exp(x0)-n*L,places=10)
            self.assertLess(omega,n*L)
            self.assertGreater(omega,n*L-.2)
        self.assertEqual(winding(x0,L,0),(x0,0.))

    def test_homogeneous_domain_characteristic_reaches_only_before_crunch(self):
        tcr=2*math.sqrt(3)
        for gap in (2.,5.,10.):
            reach=flat_dust_gap(gap,150.)
            t=reach["dust_proper_crossing_time_over_mu"]
            self.assertAlmostEqual(3*tcr*(1-(1-t/tcr)**(1/3)),gap,places=10)
            self.assertLess(reach["max_outward_areal_speed_at_crossing"],0.)
        self.assertNotIn("dust_proper_crossing_time_over_mu",flat_dust_gap(3*tcr,150.))


if __name__=="__main__":
    unittest.main()

