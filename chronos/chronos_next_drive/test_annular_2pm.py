import unittest

import numpy as np

from annular_2pm import KAPPA, cylinder, null_cone, profile
from ori_ltb import quadrature


class Annular2PMTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = staticmethod(profile())

    def test_plane_hollow_and_no_incoming_response(self):
        for t,exact in ((0.,0.),(.5,-KAPPA**2),(1.,-4*KAPPA**2),(1.5,-4*KAPPA**2),(2.,-4*KAPPA**2)):
            a,b,d = null_cone(t,64,self.data)
            self.assertAlmostEqual(a,exact,delta=2e-12)
            self.assertEqual(a,b)
            self.assertEqual(d,0.)

    def test_compact_subtraction_does_not_remove_common_tail(self):
        for t in (3.8,4.,6.):
            a,b,d = null_cone(t,64,self.data)
            self.assertEqual(a,b)
            self.assertEqual(d,0.)
            self.assertLess(a,0.)

    def test_retarded_integral_in_two_independent_coordinates(self):
        sample,_,_ = cylinder(72,self.data)
        self.assertLess(sample(2.55),0.)
        self.assertGreater(sample(2.8),0.)
        for t in (2.3,2.55,2.8,3.05,3.3,3.55):
            a,b,d = null_cone(t,72,self.data)
            self.assertAlmostEqual(a-b,d,delta=1e-13)
            self.assertAlmostEqual(d,sample(t),delta=2e-11)

    def test_nonzero_jacobi_velocity_memory_and_moment(self):
        sample,imp,moment = cylinder(72,self.data)
        p,w = quadrature(96)
        time = 2+1.8*p
        sampled = np.array([sample(t) for t in time])
        self.assertAlmostEqual(1.8*(w@sampled),imp,delta=2e-12)
        self.assertAlmostEqual(1.8*(w@(sampled*time)),moment,delta=2e-12)
        self.assertAlmostEqual(moment,.5*imp,delta=2e-13)
        self.assertGreater(imp,2e-4)
