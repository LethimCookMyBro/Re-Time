from math import isclose, pi
import unittest

from numpy.polynomial.legendre import leggauss

from compact_horizon_station import horizons, log_fluid_null, one_wrap_limit, radial_echo


class TestCompactHorizonStation(unittest.TestCase):
    def test_tortoise_against_independent_quadrature(self):
        for mass, nut, charge, station, mirror in ((0.,1.,.6,1.2,2.),(.3,1.1,.7,1.8,5.),
                (0.,1.,.99999999,.01,.16)):
            lo, hi = horizons(mass, nut, charge)
            x, w = leggauss(96)
            r = (station+mirror)/2+(mirror-station)/2*x
            check = (mirror-station)*(w @ ((r**2+nut**2)/((r-lo)*(r-hi))))
            delay, lapse, shift = radial_echo(mass, nut, charge, station, mirror)
            self.assertTrue(isclose(delay, check, rel_tol=2e-12))
            self.assertAlmostEqual(shift/lapse, delay-8*pi*nut, places=11)

    def test_one_wrap_geometry_and_threshold_not_a_horizon(self):
        args = (0.,1.,.6,1.2)
        self.assertLess(radial_echo(*args,2.)[2], 0.)
        limit = one_wrap_limit(*args)
        self.assertAlmostEqual(radial_echo(*args,limit)[2], 0., places=12)
        self.assertGreater(radial_echo(*args,limit+.02)[2], 0.)
        doubled = radial_echo(*(2*v for v in (*args,2.)))
        self.assertAlmostEqual(doubled[2], 2*radial_echo(*args,2.)[2])

    def test_require_regular_subextreme_and_finite_positive_core(self):
        for args in ((0.,1.,1.),(0.,0.,0.),(0.,1.,1.2),(0.,float("nan"),.6)):
            with self.assertRaises(ValueError):
                horizons(*args)
        with self.assertRaises(ValueError):
            radial_echo(0.,1.,.6,.7,2.)
        with self.assertRaises(ValueError):
            log_fluid_null(0.,0.)
        self.assertEqual(log_fluid_null(1.,500.), -1000.)
