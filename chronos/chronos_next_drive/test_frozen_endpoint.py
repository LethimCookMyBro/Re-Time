import unittest
import numpy as np
from frozen_endpoint import C,diagnostic,excess_axial,run

class FrozenEndpointTests(unittest.TestCase):
    def test_zero_exact_and_slope(self):
        self.assertEqual(float(excess_axial([0])[0]),0.0)
        h=1e-7
        self.assertAlmostEqual(float(excess_axial([h])[0])/h,C,places=6)

    def test_check_alternate_geometry_and_continuum_limit(self):
        d=run()
        self.assertLess(d["f_alternate_coordinates_max_abs_diff"],5e-11)
        n=d["integrals_d_unit"][-1]["normalized_total"]
        self.assertAlmostEqual(n,1,delta=4e-5)
        self.assertLess(d["max_128_256_difference_normalized_total"],5e-6)

    def test_d_rescaling(self):
        a=diagnostic(.004,d=1)
        b=diagnostic(.012,d=3)
        self.assertAlmostEqual(a["normalized_total"],b["normalized_total"],places=11)
        self.assertAlmostEqual(a["integral_measured_in_inverse_time_squared"]/9,
                               b["integral_measured_in_inverse_time_squared"],places=11)

    def test_disallowed_axial_branch(self):
        for h in (-1,.2,2,float("nan")):
            with self.assertRaises(ValueError): excess_axial(h)
        for gap in (-1,0,float("nan")):
            with self.assertRaises(ValueError): diagnostic(gap)

