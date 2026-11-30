import math
import unittest

import numpy as np

from annular_gh import fields, seed_array
from edge_causal_gate import ANNULUS


class AnnularGHSeedTests(unittest.TestCase):
    def test_positive_density_and_poisson_constraint(self):
        for s in (-1,1):
            a=seed_array(34,.126,s)
            self.assertGreaterEqual(np.min(a[...,6]),0.)
            self.assertGreater(np.max(a[...,6]),0.)
            err=np.max(abs(a[...,3]+a[...,5]+16*math.pi*a[...,6]))
            self.assertLess(err,2e-12)

    def test_equal_core_outer_and_different_shell(self):
        n,dx=27,.16
        a,b=seed_array(n,dx,1),seed_array(n,dx,-1)
        w,R,_,k=ANNULUS
        r=np.hypot(dx*np.arange(n)[:,None],dx*np.arange(n))
        mask=(r<=R)|(r>=R+w)
        np.testing.assert_array_equal(a[mask],b[mask])
        self.assertGreater(np.max(abs(a-b)),1e-3)
        np.testing.assert_array_equal(a[0,0],[0,0,0,2*k,0,-2*k,0])

    def test_analytic_jet_matches_spatial_differences(self):
        dx=1e-3
        # Local patch evaluator takes an origin-aligned grid; use a first-order
        # radius with a smaller grid and a common physical x in the hollow.
        a=seed_array(7,dx,1)
        f=(a[2,4,0]-a[2,2,0])/(2*dx)
        self.assertAlmostEqual(f,a[2,3,1],places=12)

    def test_cell_density_does_not_replace_exact_point_stress(self):
        point=seed_array(18,.2,1)
        new=seed_array(18,.2,1,averaged=True)
        np.testing.assert_array_equal(new[...,:7],point)
        self.assertGreaterEqual(np.min(new[...,7]),0.)
        # A cell centered on the bore edge includes a thin piece of the annulus.
        self.assertEqual(new[0,10,6],0.)
        self.assertGreater(new[0,10,7],0.)
        self.assertEqual(new[0,16,7],0.)

    def test_transverse_cell_reflection_of_seed(self):
        a=fields(np.array([2.12,2.55,2.71]),np.array([.35,.21,.19]),1)
        b=fields(np.array([2.12,2.55,2.71]),np.array([-.35,-.21,-.19]),1)
        np.testing.assert_array_equal(a[...,6],b[...,6])
        np.testing.assert_allclose(a[...,4],-b[...,4],atol=1e-14)

    def test_prescribed_source_divergence(self):
        x=np.array([1.5,2.05,2.18,2.41,2.67,2.75,2.85])
        y=np.full(x.shape,.15)
        h=1e-5
        for sign in (-1,1):
            point,div=fields(x,y,sign,with_div=True)
            np.testing.assert_array_equal(point,fields(x,y,sign))
            f=lambda a,b,i: fields(a,b,sign)[...,i]*fields(a,b,sign)[...,6]
            estimated=(f(x+h,y,1)-f(x-h,y,1)+f(x,y+h,2)-f(x,y-h,2))/(2*h)
            np.testing.assert_allclose(div,estimated,rtol=1e-6,atol=2e-8)
            self.assertEqual(div[0],0.)
            self.assertEqual(div[-1],0.)
