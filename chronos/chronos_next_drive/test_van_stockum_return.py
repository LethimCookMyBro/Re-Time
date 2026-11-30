import unittest

import numpy as np

from van_stockum_return import Cylinder, outside_return, rindler_cap, rindler_dec_window


class VanStockumReturnTests(unittest.TestCase):
    def setUp(self):
        self.cyl = Cylinder()

    def test_darmois_boundary_and_vacuum_parallel_null_flux(self):
        cyl = self.cyl
        for side in (0, 1):
            np.testing.assert_allclose(cyl.block(1.)[side], cyl.block(1.+1e-10)[side], atol=1e-9)
        for r in (1., 2.4, 4., 30., 158., 165., 1000.):
            H, _ = cyl.block(r)
            self.assertAlmostEqual(np.linalg.det(H)/r**2, -1., delta=1e-12)
            u = cyl.transport(r, np.array([1.,0.]))
            k = cyl.transport(r, np.array([1-cyl.w,-1.]))
            self.assertAlmostEqual(float(u@H@u), -1., delta=1e-12)
            self.assertAlmostEqual(float(k@H@k), 0., delta=1e-12)
            self.assertAlmostEqual(cyl.negative_flux(r), 1-2*cyl.w, delta=1e-12)

    def test_axial_zero_is_not_the_ergosurface(self):
        cyl = self.cyl
        ergo = cyl.radius(cyl.beta)
        low, high = cyl.first_band
        self.assertLess(ergo, low)
        self.assertAlmostEqual(cyl.block(ergo)[0][0,0], 0., delta=1e-12)
        self.assertAlmostEqual(cyl.block(low)[0][1,1], 0., delta=1e-12)
        self.assertGreater(cyl.block(ergo)[0][1,1], 0.)
        self.assertLess(cyl.block(4.)[0][1,1], 0.)
        self.assertGreater(cyl.block(high+.1)[0][1,1], 0.)

    def test_rindler_cap_uses_DEC_not_a_conical_end(self):
        cap = rindler_cap(self.cyl)
        self.assertGreater(cap['radius'], self.cyl.first_band[1])
        self.assertAlmostEqual(cap['scaled_DEC_margin'], .085, delta=1e-10)
        self.assertAlmostEqual(cap['scaled_normal_balance'], 0., delta=1e-11)
        self.assertLess(cap['induced_frame_error'], 1e-12)
        self.assertLess(cap['scaled_cone_cap_NEC_upper_bound'], -.29)
        lo, hi = cap['strict_DEC_scaled_acceleration_window']
        self.assertLess(lo, .07)
        self.assertLess(.07, hi)
        self.assertAlmostEqual(rindler_cap(self.cyl,accel=lo)['scaled_DEC_margin'], 0., delta=1e-10)
        self.assertAlmostEqual(rindler_cap(self.cyl,accel=hi)['scaled_DEC_margin'], 0., delta=1e-10)
        self.assertIsNone(rindler_dec_window(Cylinder(.8), .02))
        self.assertLess(rindler_cap(Cylinder(.8), accel=.7)['scaled_DEC_margin'], 0.)

    def test_same_proper_clock_in_the_intrinsically_causal_end(self):
        cap = rindler_cap(self.cyl)
        self.assertEqual(cap['future_t_sign'], -1.)
        a = outside_return(self.cyl, cap, panels=4)
        b = outside_return(self.cyl, cap, panels=64)
        self.assertAlmostEqual(b['station_proper_return'], -293.017800163, delta=1e-8)
        self.assertAlmostEqual(a['station_proper_return'], b['station_proper_return'], delta=1e-10)
        self.assertAlmostEqual(b['station_phase_error'], 0., delta=1e-10)
        self.assertLess(b['annular_tangent_norm'], 0.)
        self.assertLess(b['annular_future_dot'], 0.)
        self.assertGreater(b['outer_radial_T'], 0.)
        self.assertLess(outside_return(self.cyl,cap,extra_turns=1)['station_proper_return'],
                        b['station_proper_return'])
        with self.assertRaises(ValueError):
            outside_return(self.cyl, cap, turn=2.)
        with self.assertRaises(ValueError):
            outside_return(self.cyl, cap, extra_turns=.5)
