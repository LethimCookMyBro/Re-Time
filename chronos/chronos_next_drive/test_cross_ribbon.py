import unittest

import numpy as np
from numpy.polynomial.polynomial import polyder, polyval

from cross_ribbon import WIDTH, bounds, first_tidal_echo, jet_table, potential, radar, weights
from finite_gott import ribbon


class TestCrossRibbon(unittest.TestCase):
    def test_cap_moments_match_direct_log_gradient(self):
        a = 1.5
        c = potential(a)
        q, w = ribbon(1.,.1,.006,.025,240,22)
        for z in (0.,.3+.5j,1.5+1.06j,-1.8+.9j):
            f = (2*a/np.pi)*(w @ (1/(q-WIDTH*z)))
            self.assertLess(abs(f-polyval(z,polyder(c))),2e-9)
        self.assertGreater(c[2],0.)
        self.assertLess(abs(c[-1]),1e-25)

    def test_vacuum_jets_and_incoming_bound(self):
        a, r = 1.5, 2.4
        cert = bounds(a,r)
        self.assertAlmostEqual(cert["source_distance_lower_L"],.0125,places=13)
        self.assertGreater(cert["incident_min_minus_gtt"],.30)
        self.assertLess(cert["incoming_jacobi_norm_error_upper"],.035)
        J, p = jet_table(a,21,.2,20)
        self.assertEqual(J.shape,(81,21,21,10))
        self.assertLess(np.max(np.abs(J[...,0])),1-p["incident_min_minus_gtt"])
        self.assertTrue(np.all(J[...,7]+J[...,9]==0.))
        self.assertLess(np.max(np.abs(J[:,10,10,:4])),2e-15)
        self.assertLessEqual(p["recenter_shift_end"],a/2)
        self.assertTrue(np.all(J[[0,-1]]==0.))
        with self.assertRaises(ValueError):
            bounds(1.5,4.)

    def test_cubic_interpolation_value_and_slope(self):
        s = np.linspace(-2,2,21)
        for x in (-1.99,-.4,.001,1.999):
            i,v,d = weights(s,x)
            self.assertAlmostEqual(v@s[i]**3,x**3,places=13)
            self.assertAlmostEqual(d@s[i]**3,3*x*x,places=12)

    def test_free_mirror_flat_same_station_echo(self):
        t,z = np.linspace(0,1,21),np.linspace(-.8,.8,9)
        g = np.broadcast_to([-1.,0.,1.],(len(t),len(z),3))
        e = radar(t,z,g)
        self.assertAlmostEqual(e["proper_send"],.12,places=10)
        self.assertAlmostEqual(e["same_clock_elapsed"],.60,places=10)
        self.assertAlmostEqual(e["mirror_z_at_turn"],.30,places=10)
        with self.assertRaises(ValueError):
            radar(t[::-1],z,g)

    def test_first_tidal_scale_and_flat_control(self):
        full = first_tidal_echo(1.5)
        self.assertLess(full,0)
        self.assertAlmostEqual(first_tidal_echo(1.5,WIDTH/2),full/2,places=14)
        self.assertEqual(first_tidal_echo(0.),0.)


if __name__=="__main__":
    unittest.main()
