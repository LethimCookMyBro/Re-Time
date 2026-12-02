import math
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polyval

from finite_gott import (box_clearance,closed_ng,diagnostics,gott_index,line_impulse,
                         necessary_alpha,point_control,ribbon,slab_width,solve_boundary,symmetric_route)


class TestFiniteGott(unittest.TestCase):
    def test_distinguish_gott_slab_and_compact_bound(self):
        alpha=1.08
        g=64
        self.assertGreater(gott_index(alpha/(4*math.pi*g),g),1)
        self.assertLess(alpha,necessary_alpha(.975,.088))
        d=.1
        W=slab_width(d,alpha)
        self.assertAlmostEqual(alpha*alpha*(1-(d/W)**2),1.)
        self.assertGreater(slab_width(d,1.00001),20)
        x=.088/.975
        self.assertAlmostEqual(2*necessary_alpha(.975,.088)*x,necessary_alpha(.975,.088)**2-1,places=13)
        with self.assertRaises(ValueError):
            slab_width(d,1.)

    def test_ng_closure_constraints_and_surviving_straights(self):
        length,d,t=1.,.1,.17
        for g in (8,32,128):
            for at in (0.,t,-t):
                ds,x,v,q=closed_ng(length,d,g,at)
                self.assertAlmostEqual(ds.sum(),2*(g*length+d),places=10)
                np.testing.assert_allclose(ds@v,0.,atol=2e-13)
                np.testing.assert_allclose(np.sum(v*q,axis=1),0.,atol=2e-14)
                np.testing.assert_allclose(np.sum(v*v+q*q,axis=1),1.,atol=2e-14)
                beta=math.sqrt(1-1/g**2)
                side=(np.abs(v[:,0])>=beta-2e-14)
                self.assertAlmostEqual(ds[side].sum(),2*(g*length-2*abs(at)),places=10)
                np.testing.assert_allclose(x[side,0],at*v[side,0],atol=2e-13)
                np.testing.assert_allclose(x[side,1],np.sign(-v[side,0])*d/2,atol=2e-14)

    def test_end_tidal_control(self):
        a,L,d=1.08,1.,.05
        f,K=line_impulse(L,d,a)
        z,w=leggauss(200)
        z=z*L/2
        w=w*L/2
        self.assertAlmostEqual(f,float(w@(d/(d*d+z*z)))/math.pi,places=11)
        self.assertAlmostEqual(K,-(2*a/math.pi)*(w@((z*z-d*d)/(d*d+z*z)**2)),places=10)
        self.assertLess(f,1.)

    def test_null_route_grows_at_same_scale_as_penrose_length_bound(self):
        alpha,d,g=1.08,.1,10_000.
        x,y=symmetric_route(d,alpha/(4*math.pi*g),g)
        limit=d*alpha/(alpha*alpha-1)
        self.assertAlmostEqual(x,limit,places=7)
        self.assertAlmostEqual(y,d*(alpha*alpha+1)/(2*(alpha*alpha-1)),places=7)
        self.assertGreater(2*x,1.)
        self.assertLess(line_impulse(1.,y,alpha)[0],.5)

    def test_exact_eg_point_and_finite_radial_source(self):
        a=.37
        c=point_control(1.,a)
        z0=polyval(a,c)
        d=diagnostics(c,1.,np.array([z0+0j]),np.array([1.]))
        self.assertLess(d["max_relative_flux_product_residual"],2e-12)
        self.assertGreater(d["re_derivative_lower"],0.)
        x,w=leggauss(12)
        p=(x+1)/2
        w=w*(1-p)**2
        w/=w.sum()
        th=2*math.pi*np.arange(48)/48
        z=(z0+.012*np.sqrt(p[:,None])*np.exp(1j*th)).ravel()
        s=diagnostics(c,1.,z,np.repeat(w/len(th),len(th)))
        self.assertLess(s["max_relative_flux_product_residual"],2e-12)

    def test_finite_ribbon_fourier_and_independent_source_grid(self):
        x,w=ribbon(1.,.1,.006,.025,22,8)
        self.assertAlmostEqual(w.sum(),.975,places=13)
        self.assertTrue(np.all(w>0))
        c,n=solve_boundary(2.2,x,w,55)
        xx,ww=ribbon(1.,.1,.006,.025,34,12)
        s=diagnostics(c,2.2,xx,ww,800)
        self.assertLess(s["max_relative_flux_product_residual"],3e-6)
        self.assertGreater(s["re_derivative_lower"],.30)
        self.assertGreater(box_clearance(c,1.,.1,.006),.10)
        self.assertLess(n,110)
