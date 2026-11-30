import math
import unittest

import numpy as np

from mmp_passive_mixer import (commensurate_spectrum, energy_force, identity_force,
                               return_sample, run)


class MMPPassiveMixerTests(unittest.TestCase):
    def test_unequal_ns_constant_and_periodic_limits(self):
        b = np.array([.6,2.,3.5]); t = 1.2
        neg,force = energy_force(t,b,np.eye(3),48)
        self.assertAlmostEqual(neg,-math.pi/6*np.sum(1/(t+b)),places=12)
        self.assertAlmostEqual(force,identity_force(t,b),places=12)
        pos,force_plus = energy_force(t,b,-np.eye(3),64)
        self.assertAlmostEqual(pos,-2*neg,delta=2e-7)
        self.assertAlmostEqual(force_plus,-2*force,places=11)

    def test_commensurate_independent_fermion_ladders(self):
        for theta in (.15,.83,1.73,2.61):
            u = np.array([[math.cos(theta),-math.sin(theta)],[math.sin(theta),math.cos(theta)]])
            e,_ = energy_force(.5,(.5,2.5),u)
            self.assertAlmostEqual(e,commensurate_spectrum(1,3,theta),places=11)

    def test_stationary_derivative_and_strict_unitary_bound(self):
        rng = np.random.default_rng(413)
        b = (1.,1.3,3.8,10.)
        for t in (.3,2.7,14.):
            z = rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
            u,_ = np.linalg.qr(z)
            e,f = energy_force(t,b,u)
            h = 1e-4
            self.assertLess(f,identity_force(t,b))
            self.assertGreater(e,energy_force(t,b,np.eye(4))[0])
            self.assertAlmostEqual(f,(energy_force(t+h,b,u)[0]-energy_force(t-h,b,u)[0])/(2*h),delta=3e-8)
        with self.assertRaises(ValueError):
            energy_force(2.,(1.,2.),np.ones((2,2)))

    def test_signed_causal_recurrence_and_channel_swap(self):
        ls = (2.,3.)
        u = np.array([[0.,1.],[1.,0.]])
        x = np.array([1.,0.])
        for t in (-.1,0.,2.,2.1,2.99):
            np.testing.assert_array_equal(return_sample(t,ls,u,x),[0,0])
        np.testing.assert_allclose(return_sample(3.1,ls,u,x),[0,-1])
        np.testing.assert_allclose(return_sample(5.1,ls,u,x),[1,0])
        with self.assertRaises(ValueError):
            return_sample(6.,ls,u,x)

    def test_common_throat_opening_shifts_only_later(self):
        out = run(16,24)
        ident,weak,strong,large,periodic = out['cases']
        self.assertLess(ident['stationary_throat'],weak['stationary_throat'])
        self.assertLess(weak['stationary_throat'],strong['stationary_throat'])
        self.assertLess(large['force_ratio_at_unmixed_throat'],strong['force_ratio_at_unmixed_throat'])
        self.assertIsNone(periodic['stationary_throat'])
        self.assertEqual(out['earlier_bit'],'NOT_DEMONSTRATED')
        for row in (ident,weak,strong):
            self.assertEqual(row['response'][1]['transfer_norm'],0.)
            self.assertGreater(row['response'][2]['transfer_norm'],0.)
