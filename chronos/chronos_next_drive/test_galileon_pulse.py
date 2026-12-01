import math
import unittest

import numpy as np

from galileon_pulse import (BETA, READ, WRITE, T_WIDTH, X_WIDTH, bump,
                            coefficients, cover, readout)


class TestGalileonPulse(unittest.TestCase):
    def test_rotated_mass_and_source_basis(self):
        self.assertAlmostEqual(float((READ*WRITE).sum()),0.,places=15)
        self.assertAlmostEqual(float((READ*READ).sum()),1.,places=15)
        self.assertAlmostEqual(float(.4**2*np.prod(READ)),.0411596604342,places=13)
        self.assertEqual(float(bump(1.01)),0.)

    def test_manufactured_coefficient_derivatives(self):
        x = np.array([-20.,-2.,0.,2.,20.])
        h = 1e-5
        for s in (-.2,50.,90.):
            a,b,c,*d = coefficients(s,x)
            self.assertTrue(np.all(a>0.165))
            self.assertTrue(np.all(c+b*b/a>0))
            for plus,minus,dd in zip(coefficients(s+h,x)[:3],coefficients(s-h,x)[:3],d):
                np.testing.assert_allclose((plus-minus)/(2*h),dd,atol=3e-9,rtol=0.)

    def test_flat_retarded_response_and_source_sign(self):
        clock,y,e = cover(840,0.,end=50.24,windings=0,flat=True,probe=WRITE,order=8)
        _,opposite,_ = cover(840,0.,end=50.24,windings=0,flat=True,probe=WRITE,order=8,sign=-1.)
        np.testing.assert_array_equal(opposite,-y)
        normalized = math.prod(2*k/(2*k+1) for k in range(1,7))*2
        expected = .5*T_WIDTH*X_WIDTH*normalized**2
        self.assertAlmostEqual(y[0,-1]/expected,1.,delta=.001)
        self.assertLess(np.max(np.abs(y[:,clock<49.95])),1e-9)
        self.assertEqual(e["background_work"],0.)
        self.assertLess(abs(e["balance_error"])/e["source_work"],1e-4)

    def test_receiver_causal_step(self):
        t = np.arange(0.,8.)
        raw = np.maximum(t-3.,0.)
        omega = .8
        out = readout(t,raw,omega)
        np.testing.assert_allclose(out,raw-(1-np.exp(-omega*raw))/omega,atol=2e-15)
        self.assertTrue(np.all(out[t<=3.] == 0.))
