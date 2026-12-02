import unittest
from math import exp

import numpy as np
from numpy.polynomial.legendre import leggauss

from af_ribbon import (Ribbons, bowen_york, floor_upper, green_bounds, momentum_moments,
                       plateau_exponent, point_and_band_bounds, probe, quadrature, root4,
                       seed_needed_for_floor)


class TestAFRibbons(unittest.TestCase):
    def test_barrier_monotone_and_amplitude_scaling(self):
        nx=2*sum(exp(-1/(x*(1-x)))/32 for x in np.arange(1,16)/32)
        ny=2*sum(exp(-1/(1-(j/32)**2))/32 for j in range(1,32))
        self.assertGreater(nx,.00645)
        self.assertGreater(ny,.4209)
        self.assertLess(exp(-5),2.5*.00645*.4209)
        a=Ribbons()
        for x in (.001,1.,20.,1e9):
            s=root4(x)
            self.assertAlmostEqual((s-1)*s**3/x,1.,places=11)
        bounds=[point_and_band_bounds(a,v,.2) for v in (0,1.08,1.5,10,100)]
        self.assertEqual(bounds[0]["alpha_slice_upper"],0)
        self.assertGreater(bounds[2]["psi_lower"],1.24)
        self.assertLess(bounds[2]["alpha_slice_upper"],.66)
        self.assertLess(bounds[2]["alpha_axis_volume_upper"],bounds[2]["alpha_slice_upper"])
        self.assertTrue(all(a["alpha_slice_upper"]<a["arbitrary_amplitude_alpha_cap"] for a in bounds))
        thin=Ribbons(pulse=1e-9,halfwidth=6e-10)
        self.assertLess(point_and_band_bounds(thin,1e30,.2)["arbitrary_amplitude_alpha_cap"],1.)

    def test_two_beam_plateau_calibration(self):
        s=Ribbons()
        v=floor_upper(s,1.5)
        self.assertLess(v,.53)
        self.assertAlmostEqual(v*exp(plateau_exponent(s)*v),1.5,places=13)
        self.assertGreater(seed_needed_for_floor(s,1.5),27.)
        self.assertEqual(floor_upper(s,0.),0.)
        with self.assertRaises(ValueError):
            green_bounds(s,.5)
        with self.assertRaises(ValueError):
            Ribbons(impact=.001,xcenter=.001)

    def test_smooth_momentum_direction_floor(self):
        s=momentum_moments()
        self.assertGreater(s["flux_fraction"],.996)
        self.assertGreater(s["min_null_projection_over_rho_omega2"],1e-7)
        self.assertAlmostEqual(1-2*s["flux_fraction"]+s["parallel_stress_fraction"],
                               s["min_null_projection_over_rho_omega2"],places=14)
        for r in (.04,.12,.62):
            c,w=leggauss(50)
            p=1+r*c
            e=np.sqrt(1+2*r*c+r*r)
            c4=.5*(w@((e-p)**2/e))
            self.assertAlmostEqual(c4,2*r**4/15,places=14)

    def test_york_normalization_surface_flux_and_symmetry(self):
        j=np.array([.6,.13,.85])
        z,w=leggauss(24)
        angles=np.arange(48)*np.pi/24
        r=np.sqrt(1-z*z)
        p=np.stack([r[:,None]*np.cos(angles),r[:,None]*np.sin(angles),z[:,None]+np.zeros(48)],axis=-1)
        A=bowen_york(p,j)
        self.assertLess(np.max(np.abs(np.trace(A,axis1=-1,axis2=-2))),2e-15)
        flux=np.einsum("s,stij,stj->i",w,A,p)*np.pi/24
        self.assertLess(np.linalg.norm(flux-8*np.pi*j),1e-13)
        self.assertTrue(np.array_equal(bowen_york(p,-j),-A))

    def test_compact_seed_energy_angular_momentum_and_vacuum(self):
        a=Ribbons()
        coord,w=quadrature(a,11,42)
        self.assertAlmostEqual(w.sum(),a.length-a.taper,places=13)
        u,A,J=probe(a,(coord,w),(0.,0.,0.))
        self.assertGreater(u,2.)
        self.assertGreater(np.linalg.norm(A),.1)
        self.assertLess(J,0.)
        self.assertLess(abs(np.trace(A)),5e-14)
        self.assertEqual(probe(a,(coord,w),(0.,0.,0.),0.)[2],0.)
        with self.assertRaises(ValueError):
            probe(a,(coord,w),(-a.xcenter,a.impact/2,0.))
