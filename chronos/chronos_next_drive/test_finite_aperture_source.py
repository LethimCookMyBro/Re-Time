from math import sqrt
import unittest

import numpy as np

from finite_aperture_source import Beam, RetardedAperture, axial_metric, proper_echo


class FiniteApertureTests(unittest.TestCase):
    def setUp(self):
        self.beam = Beam(1, 0., .3, 2., .2, 1., 1.2)
        self.model = RetardedAperture((self.beam,), (.12,.21,.17), .22, .001, 5, 12)

    def test_validation_and_vertex_four_momentum(self):
        with self.assertRaises(ValueError):
            Beam(1, 0., .3, 2., .5, 1., 1.2)
        with self.assertRaises(ValueError):
            self.model.trace_reversed(0., (0., 0., .17))
        E, me, ma = self.beam.energy, self.beam.emitter, self.beam.absorber
        self.assertAlmostEqual(sqrt((me-E)**2-E**2), sqrt(me*me-2*me*E))
        self.assertAlmostEqual(sqrt((ma+E)**2-E**2), sqrt(ma*ma+2*ma*E))
        self.assertAlmostEqual((me-E)+(ma+E), me+ma)

    def test_both_fronts_and_static_limit(self):
        p = (.4,.05,.95)
        first, slack = self.model.choice_front(p, -3.2)
        self.assertGreater(slack, 0.)
        off = self.model.trace_reversed(-15., p, active=False)
        np.testing.assert_array_equal(self.model.trace_reversed(first-1.e-6, p), off)
        # Changing only the absorber mass must not change the signal until its recoil front arrives.
        heavier = RetardedAperture((Beam(1, 0., .3, 2., .2, 1., 1.7),), (.12,.21,.17), .22, .001, 5, 12)
        def difference(model, t):
            return model.trace_reversed(t, p)-model.trace_reversed(t, p, active=False)
        early = difference(self.model, 2.)
        self.assertGreater(np.max(np.abs(early)), 1.e-5)
        np.testing.assert_allclose(early, difference(heavier, 2.), atol=3.e-18, rtol=0.)
        self.assertGreater(np.max(np.abs(difference(heavier, 5.)-difference(self.model, 5.))), 1.e-6)

    def test_recoil_ward_and_proxy_cones(self):
        t, x, y, z = 4., 1.4, .05, .95
        delta = 2.e-4
        def f(time, xp):
            return self.model.trace_reversed(time,(xp,y,z))
        time = (f(t+delta,x)-f(t-delta,x))/(2*delta)
        space = (f(t,x+delta)-f(t,x-delta))/(2*delta)
        self.assertLess(np.max(np.abs(time[:2]+space[1:])), 1.e-8)
        A, shift, _ = axial_metric(f(t,x))
        self.assertGreater(A, abs(shift))
        self.assertGreaterEqual(A+shift, 0.)
        self.assertLess(A, self.model.route_bound(-.8, 2.5, y, z))
        self.assertLess(A, self.model.global_bound())
        self.assertLess(self.model.global_bound(), 1.)
        self.assertLess(A*A-shift*shift, 1.)

    def test_clock_is_not_coordinate_echo(self):
        const = proper_echo(lambda t, x: (.002,.003,.004), -3.2, -.8, 2.5, 2, .01)
        self.assertAlmostEqual(const["elapsed"], 6.6+3.3*.004, places=13)
        self.assertAlmostEqual(const["endpoint"], 0., places=13)

    def test_free_endpoints_cancel_pure_gauge(self):
        from math import cos, sin
        def pure_gauge(t, x):
            u = t+3.2
            return -6.e-4*u*u*sin(x), (4.e-4*u-1.e-4*u**3)*cos(x), -4.e-4*u*u*sin(x)
        fake = proper_echo(pure_gauge, -3.2, -.8, 2.5, 2, .002)
        self.assertGreater(abs(fake["light"]), 1.e-3)
        self.assertAlmostEqual(fake["elapsed"], 6.6, places=12)
