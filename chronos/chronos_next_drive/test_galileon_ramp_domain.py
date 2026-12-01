import math
import unittest

from galileon_ramp_domain import (A, BETA, L, S, bounds, envelope,
                                 numerical, station_slope, turn)


class TestGalileonRampDomain(unittest.TestCase):
    def test_flat_and_frozen_phase_limits(self):
        self.assertAlmostEqual(turn(envelope,0.,-20.,128)+20.,math.pi,places=12)
        self.assertAlmostEqual(turn(envelope,0.,90.,512)-90.,math.pi-A*S,delta=1e-9)
        self.assertAlmostEqual(turn(station_slope,0.,-20.,128)+20.,L,places=12)

    def test_independent_parameterizations(self):
        for t in (0.,39.,52.,63.,80.):
            for x in (0.,.2,1.5,3.1,4.7,6.):
                k = envelope(t+x,t)
                self.assertAlmostEqual(station_slope(x,t),k/(1-k),places=12)
                self.assertGreater(BETA+(1-BETA)*k,0.)
        for theta in (.2,1.5,3.3,4.9):
            self.assertLessEqual(envelope(theta,52.),.5)

    def test_bounds_and_bracket(self):
        b = bounds()
        self.assertLess(b["integrated_log_gap_upper"],-.003)
        self.assertLess(b["single_mode_temporal_norm_upper"],-.72)
        self.assertGreater(turn(envelope,0.,50.,256)-50.,.17)
        self.assertLess(turn(envelope,0.,55.,256)-55.,-.19)

    def test_same_station_and_domain(self):
        out = numerical(512)
        self.assertAlmostEqual(out["station_x0"],52.75867,delta=.001)
        self.assertAlmostEqual(out["phase_fixed_point"],52.22010,delta=.001)
        self.assertAlmostEqual(out["minimum_t_and_phase"][0],51.46162,delta=.001)
        self.assertAlmostEqual(out["maximum_t_and_phase"][0],52.98154,delta=.001)
        self.assertAlmostEqual(out["orbit_residual"],0.,places=10)
        self.assertAlmostEqual(out["phase_return_slope_fd"],.92437,delta=.002)
        for row in out["returns"]:
            self.assertEqual(row["read_in_domain"],row["delay"]>0)
            self.assertGreater(abs(row["delay"]),.015)
