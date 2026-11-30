import math
import unittest

from aperture import exact_chord, sampled_chord, threshold_phi


class ApertureTest(unittest.TestCase):
    def test_limits_and_sign(self):
        self.assertEqual(exact_chord(60, 0, 120), 60)
        self.assertEqual(exact_chord(60, 2, 0), 60)
        self.assertEqual(exact_chord(60, 2, 180), 56)
        self.assertEqual(74-2-exact_chord(60, 2, 0)/.8, -3)
        self.assertEqual(74-2-exact_chord(60, 2, 180)/.8, 2)
        self.assertIsNone(threshold_phi(60, 2, .8, 60, 2))

    def test_formula_vs_direct_angular_scan(self):
        for phi in (0, 5, 17, 61, 74, 120, 180):
            exact = exact_chord(60, 2, phi)
            low, _ = sampled_chord(60, 2, phi, 128)
            high, count = sampled_chord(60, 2, phi, 8192)
            self.assertGreater(count, 0)
            self.assertGreaterEqual(high+1e-12, exact)
            self.assertLess(abs(high-exact), 2e-6)
            self.assertLessEqual(abs(high-exact), abs(low-exact)+1e-12)

    def test_repeat_at_other_scales(self):
        for L, R in ((6, 2), (150, 1), (2.01, 1)):
            for phi in (2, 58, 95, 156):
                num, count = sampled_chord(L, R, phi, 8192)
                self.assertGreater(count, 0)
                self.assertAlmostEqual(num, exact_chord(L, R, phi), places=5)

    def test_boundary_and_domain(self):
        phi = threshold_phi(60, 2, .8, 74, 2)
        self.assertAlmostEqual(phi, 2*math.degrees(math.asin(.6)), places=10)
        self.assertAlmostEqual(74-2-exact_chord(60, 2, phi)/.8, 0)
        for inp in ((1, 1, 0), (2, -1, 4), (10, 1, 182), (10, 1, math.nan)):
            with self.assertRaises(ValueError):
                exact_chord(*inp)


if __name__ == "__main__":
    unittest.main()
