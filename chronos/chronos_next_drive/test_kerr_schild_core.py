import unittest
from dataclasses import replace
from math import pi

import numpy as np

from kerr_schild_core import (controls, eigen_sources, exterior_return, inward_access, orbit,
                             projection_exposure_floor, projection_floor, smooth_deposit_ceiling, strongest_ray, thresholds,
                             time_norms)


class KerrSchildCore(unittest.TestCase):
    inner,outer=controls()

    def test_flat_and_outer_kerr_exact_jets(self):
        p=self.inner
        self.assertEqual(tuple(p.jets(.2*p.join)),(0,0,0))
        self.assertEqual(tuple(p.jets(p.join)),(1,0,0))
        self.assertEqual(tuple(p.jets(3*p.join)),(1,0,0))

    def test_necessity_floor_and_smooth_sharpness(self):
        a,q=self.inner.a,self.inner.join
        w=strongest_ray(a,.2*q,q)
        self.assertGreater(w['cos_theta'],0)
        self.assertGreater(w['sharp_infimum'],1.45e9)
        self.assertGreater(w['sharp_infimum'],projection_floor(.2*q,q,0.))
        a0=smooth_deposit_ceiling(.2*q,q,w['b'],.01)
        a1=smooth_deposit_ceiling(.2*q,q,w['b'],.0005)
        self.assertLess(a1['ceiling']/w['sharp_infimum'],1.011)
        self.assertGreater(a0['ceiling'],a1['ceiling'])
        self.assertGreater(a1['ceiling'],w['sharp_infimum'])
        self.assertGreater(projection_floor(.2*q,q,w['b'],ratio=1.),3.95e9)
        with self.assertRaises(ValueError):projection_floor(0.,q,0.)

    def test_integrated_exposure_floor_against_quadrature(self):
        p,q,b=.2*self.inner.join,self.inner.join,self.inner.a/70
        z,w=np.polynomial.legendre.leggauss(64)
        r=p+(z+1)*(q-p)/2
        moment=(q-p)/2*(w@((r*r+b*b)**2/r**2))
        self.assertAlmostEqual(projection_exposure_floor(p,q,b)*moment,1.,places=13)
        self.assertGreater(projection_exposure_floor(p,q,0.),projection_exposure_floor(p,q,b))
        with self.assertRaises(ValueError):projection_exposure_floor(0.,q,b)

    def test_slice_failure_does_not_detect_critical_chronology(self):
        p=self.outer
        th=thresholds(p)
        self.assertAlmostEqual(th['chronology'],.6379809866136,places=12)
        self.assertLess(th['ks_slice'],th['chronology'])
        smaller=replace(p,depth=(th['ks_slice']+th['chronology'])/2)
        q=th['ks_slice_r']
        ks,bl=time_norms(smaller,q)
        self.assertGreater(ks,0)
        self.assertLess(bl,0)
        r=np.linspace(p.center-p.width,p.center+p.width,180)
        self.assertLess(max(time_norms(smaller,r)[1]),0)
        with self.assertRaises(ValueError):orbit(smaller)

    def test_positive_control_stays_temporal_without_nec(self):
        p=replace(self.inner,depth=0)
        r=np.linspace(p.ramp,p.join,200)
        ks,bl=time_norms(p,r)
        self.assertLess(max(ks),0.)
        self.assertTrue(np.array_equal(ks,bl))
        rho,xi=eigen_sources(p,r,1.)
        self.assertGreaterEqual(min(rho),0.)
        self.assertLess(min(xi),-1e6)

    def test_orbit_proper_time_and_free_geodesic(self):
        q=orbit(self.inner)
        self.assertGreater(q['null_orientation'],0.)
        self.assertLess(q['courier_norm'],0.)
        self.assertLess(abs(q['stationary_derivative']),3e-12)
        self.assertLess(q['station_proper_shift'],-.09)
        self.assertAlmostEqual(q['courier_elapsed'],2*pi*np.sqrt(-q['courier_norm']),places=13)
        rho,xi=eigen_sources(self.inner,q['radius'],0.)
        self.assertLess(xi,0.)
        self.assertLess(rho,0.)

    def test_inner_infall_not_same_exterior_return(self):
        w=inward_access(self.inner,4.)
        self.assertGreater(w['minimum_inward_radial_speed'],39.)
        self.assertLess(w['norm_residual'],1e-9)
        self.assertTrue(w['outward_trapped_slab'])
        with self.assertRaises(ValueError):exterior_return(self.inner,4.)

    def test_horizonless_exterior_itinerary(self):
        q=exterior_return(self.outer,4.)
        self.assertEqual(q['turns'],1233)
        self.assertLess(q['radial_norm_upper'],0.)
        self.assertAlmostEqual(q['station_proper_shift'],-.080218208094,places=11)
        self.assertGreater(q['connector_total_T'],0.)


if __name__=='__main__':
    unittest.main()
