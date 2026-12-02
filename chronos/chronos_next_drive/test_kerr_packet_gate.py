import unittest

import numpy as np

from kerr_packet_gate import Kerr, exact_infall, finite_v_band, packet, scatter, steering, winding


class TestKerrPacketGate(unittest.TestCase):
    def test_timelike_witness_and_disk_gate(self):
        for a in (.2,.8,.99):
            k=Kerr(a)
            r=np.linspace(.03,4,25)
            self.assertLess(k.P(k.rm,1.,2.),0)
            self.assertGreater(k.P(k.rp,1.,2.),0)
            self.assertTrue(np.allclose(k.R(r,1.,2.,0.),2*r*((r-1)**2+(1-a)*(3-a))))
            E=1.6
            Q=a*a*(1-E*E)
            self.assertGreater(k.R(0.,E,0.,Q),0.)
            self.assertGreater(k.P(k.rm,E,0.),0.)
        d=exact_infall(Kerr())
        self.assertAlmostEqual(d["kappa_s_vdot"][-1],1.,places=6)
        self.assertGreater(d["exterior_to_capture_proper"],d["exterior_to_CH_proper"])
        b=finite_v_band(Kerr())
        self.assertLess(b["g_phiphi"],0.)
        self.assertGreater(b["R_lower_negative_interval"],0.)
        self.assertGreater(b["P_minus"],0.)
        self.assertAlmostEqual(b["minus_kappa_s_udot"],1.,places=5)

    def test_station_steering_and_distinct_clock_events(self):
        k=Kerr()
        r=steering(k,exact_infall(k),32)
        self.assertLess(r["initial_tangent_residual"],1e-12)
        self.assertLess(r["final_station_residual"],1e-12)
        self.assertLess(r["max_unit_residual"],1e-9)
        self.assertGreater(r["minimum_sampled_Sigma"],.03)
        w=winding(k)
        self.assertLess(w["future_inner_product"],0.)
        self.assertLess(w["station_read_minus_send"],-12)
        self.assertGreater(w["courier_proper"],1.)
        with self.assertRaises(ValueError):
            winding(k,b=.7)

    def test_separated_wave_coefficients_and_wronskian(self):
        k=Kerr()
        w=np.array([.002,.035,.12,.30])
        T,B,A,S=scatter(k,w,24.,3200)
        ratio=k.S(k.rp)/k.S(k.rm)
        self.assertAlmostEqual(T[0].real,(1+ratio)/2,places=3)
        self.assertAlmostEqual(B[0].real,(1-ratio)/2,places=3)
        self.assertLess(np.max(np.abs(np.abs(T)**2-np.abs(B)**2-ratio)),3e-8)
        self.assertTrue(np.all(S>0.))
        self.assertAlmostEqual(A[0]/-(k.a*w[0])**2,1/3,places=5)

    def test_weighted_packet_control(self):
        d=packet(Kerr(),32,2800)
        self.assertGreater(d["T_flux_gain"],4.)
        self.assertGreater(d["log10_transverse_norm"][-1],60.)
        self.assertGreater(d["log10_reflected_norm_at_negative_u"][-1],60.)
        self.assertLess(d["unweighted"][-1],.005)
        self.assertTrue(np.all(np.diff(d["log10_transverse_norm"])>0))
        with self.assertRaises(ValueError):
            Kerr(1.)
