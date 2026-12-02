from math import pi, sinh
from unittest import TestCase

import numpy as np

from pp_null_momentum import localized_floor, plane_charge, squeeze_moments, squeezed_vv


class TestPPNullMomentum(TestCase):
    def test_vacuum_and_nonvacuum_charge(self):
        self.assertEqual(plane_charge([.1, 2.], [0., 0.]), 0)
        self.assertAlmostEqual(plane_charge([.1, 2.], [.5, .25]), .55)
        self.assertGreater(plane_charge([1e-16], [1.]), 0.)

    def test_signed_local_squeezing_not_negative_occupation(self):
        n, m = squeeze_moments(.6, pi)
        self.assertAlmostEqual(n, sinh(.6)**2)
        self.assertAlmostEqual(abs(m)**2, n*(n+1))
        self.assertLess(float(squeezed_vv(1j, .6, pi)), 0)
        self.assertGreater(float(squeezed_vv(1, .6, pi)), 0)

    def test_exact_full_period_interference_control(self):
        # Computational quadrature for a monochromatic test, not a periodic spacetime.
        v = np.arange(96)*2*pi/96
        stress = squeezed_vv(np.exp(-3j*v), .6, .2)
        self.assertAlmostEqual(float(np.mean(stress)), 2*sinh(.6)**2)

    def test_inverse_size_and_energy_lower_bound(self):
        self.assertAlmostEqual(localized_floor(2., .5, 10.), .8)
        self.assertAlmostEqual(localized_floor(2., .5, 10., 3.), 2.6)
        self.assertAlmostEqual(localized_floor(2., 1., 10.), .2)
        self.assertAlmostEqual(localized_floor(2., .5, 20.), .4)

    def test_boundary_validation(self):
        for p,n in (([0.], [1.]), ([1.], [-1.]), ([1.,2.], [1.]), ([1.], [float('nan')])):
            with self.assertRaises(ValueError):
                plane_charge(p,n)
        for x in ((1.,0.,1.), (1.,1.,0.), (1.,1.,1.,-1.), (1.,float('inf'),1.)):
            with self.assertRaises(ValueError):
                localized_floor(*x)
        with self.assertRaises(ValueError):
            squeeze_moments(-1.)
