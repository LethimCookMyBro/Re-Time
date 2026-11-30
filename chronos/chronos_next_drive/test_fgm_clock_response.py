import math
import unittest

import numpy as np

from fgm_clock_response import (
    LA, LB, N, STATIC, chart_control, fgm_opening_only, impulse, late_minimum, postlaunch_bound,
    replay, unit_lum, waveform,
)
from fgm_state_junction import incident
from transparent_vaidya import ON, evolve


class ClockResponseTest(unittest.TestCase):
    def test_static_and_causal_support(self):
        before = ON-LA-LB-1e-6
        np.testing.assert_array_equal(impulse(before,ON),np.zeros(5))
        self.assertEqual(waveform(before,unit_lum)["total"],0.)
        self.assertGreater(waveform(before+1,unit_lum)["total"],0.)
        self.assertAlmostEqual(replay(-150.,1e-6)["elapsed_station_proper"],STATIC,places=9)

    def test_postlaunch_witness_and_controls(self):
        for v in (-20.,0.,8.,13.,100.):
            for t in np.linspace(v,v+LA+LB,35):
                self.assertGreaterEqual(sum(impulse(v,t))+1e-10,postlaunch_bound(v,t))
        self.assertEqual(postlaunch_bound(0.,LA+LB),0.)
        self.assertLess(waveform(late_minimum(unit_lum)["emission_label"],unit_lum)["total"],0.)
        with self.assertRaises(ValueError):
            postlaunch_bound(0.,-1.)

    def test_full_gauge_boundary_cancellation(self):
        a = chart_control(13.)
        self.assertLess(abs(a["proper_residual"]),1e-9)
        for key in ("station","seams","relay"):
            self.assertGreater(abs(a["proper_residual"]-N*a[key]),.1)

    def test_transparent_source_tangent_against_fixed_clock_replay(self):
        v,eps = 13.,1e-6
        a = waveform(v,unit_lum)
        hi,lo = [replay(v,p,n=2200,h=.03) for p in (eps,-eps)]
        self.assertEqual(hi["clock_launch"],lo["clock_launch"])
        self.assertNotEqual(hi["v_send"],lo["v_send"])
        slope = (hi["elapsed_station_proper"]-lo["elapsed_station_proper"])/(2*eps)
        self.assertLess(abs(slope-a["total"]),.002)
        self.assertGreater(hi["elapsed_station_proper"],STATIC)
        self.assertGreater(a["shell_map"]+a["moving_crossing"],1000.)

    def test_prepared_phase_and_finite_positive_lapse(self):
        phase = late_minimum(unit_lum)
        self.assertAlmostEqual(phase["minimum"],waveform(phase["emission_label"],unit_lum)["total"],places=8)
        v = phase["emission_label"]
        out = replay(v,1e-5,n=2200)
        self.assertGreater(out["min_seam_f"],0.)
        self.assertTrue(0.<out["elapsed_station_proper"]<STATIC)
        self.assertLess(out["v_send"],out["v_received"])

    def test_identify_exterior_advance_not_a_throat_shift(self):
        s = incident(1.)
        a = waveform(-21.6875,lambda v:s(v)[1])
        self.assertEqual((a["shell_map"],a["moving_crossing"],a["B_inward"]),(0.,0.,0.))
        self.assertLess(a["A_outward"]+a["station_clock"],-.18)
        with self.assertRaises(ValueError):
            evolve(duration=math.inf)

    def test_opening_only_does_not_erase_route_deficit(self):
        d = fgm_opening_only()
        self.assertGreater(d["required_w"],1e10)
        self.assertGreater(d["remaining_proper_margin_at_w_eq_1"],170.)
        self.assertLess(d["proper_gain_if_opening_doubles"],5.)


if __name__=="__main__":
    unittest.main()
