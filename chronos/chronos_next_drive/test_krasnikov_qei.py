from math import hypot, log, sqrt
from unittest import TestCase

from krasnikov_qei import cone, diamond, reference_depth_needed, trace_burden, tube_weight


class TestKrasnikovQEI(TestCase):
    def test_uniform_cones_and_saturation(self):
        self.assertEqual(cone(-.75), (-1., 8., 1.))
        self.assertAlmostEqual(cone(1)[0], -15/64)
        for k in (-.75, -.4, -.1, .4, 1):
            t_sq, axis, transverse = cone(k)
            a, b = (1+k)/2, (1+k)/2-1/8
            self.assertAlmostEqual(a-b, 1/axis)
            self.assertAlmostEqual(-t_sq*transverse**2, 1)
            for x, y, z in ((1, 2, 0), (-2, 0, 1), (1, 0, 0), (0, 0, 2)):
                dt = sqrt((a*x)**2+y*y+z*z)-b*x
                self.assertGreater(dt, 0)
                self.assertLessEqual(abs(x)/dt, axis+1e-14)
                self.assertLessEqual(hypot(y, z)/dt, transverse+1e-14)

    def test_invalid_cone_branch(self):
        for bad in (-1, 1.1, float('nan')):
            with self.assertRaises(ValueError):
                cone(bad)

    def test_diamond_is_settled_before_second_tube(self):
        d = diamond()
        self.assertLess(d['cauchy_time'][1], 30)
        self.assertEqual(d['exterior_time'], (23.875, 24.125))
        self.assertGreater(d['switch_reserve'], 0)
        self.assertEqual(d['sampler_half_width'], 1/128)
        self.assertEqual(tube_weight(d['exterior_time'][0], d['x'][1], d['r'][1]), 1.)
        self.assertEqual(tube_weight(3, 6, .625), 0.)
        self.assertAlmostEqual(tube_weight(30, .25, .625) + tube_weight(30, .75, .625), 1)

    def test_reject_oversized_or_invalid_cell(self):
        for h in (0, -.01, .1, float('inf')):
            with self.assertRaises(ValueError):
                diamond(h)

    def test_qei_weight_compares_a_certified_reference(self):
        self.assertAlmostEqual(reference_depth_needed(3, 100, 10, -.4, 2), 15000-.4*log(10))
        self.assertEqual(reference_depth_needed(3, 1, 1, -.4), 3)
        with self.assertRaises(ValueError):
            reference_depth_needed(3, 1, 1, 0, 0)

    def test_trace_flat_and_coupling_controls(self):
        self.assertEqual(trace_burden(0, 0, 0), (0, 0))
        conf, minimal = trace_burden(1, 1, 1), trace_burden(1, 1, 1, 0)
        self.assertGreater(conf[0], 0)
        self.assertGreater(conf[1], 0)
        self.assertEqual(conf[0], minimal[0])
        self.assertGreater(minimal[1], conf[1])
        with self.assertRaises(ValueError):
            trace_burden(1, -1, 1)
