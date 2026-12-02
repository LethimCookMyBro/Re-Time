from math import exp, expm1, pi
import unittest

from closed_scalar_pump import BUMP, cosine_kernel, energy, gaussian, gaussian_density, log_integrand, pump_sampled_null, timelike_potential, vacuum_null_rms, wave, weak_time_bounds


class ClosedScalarPumpTests(unittest.TestCase):
    def test_free_packet_is_regular_and_has_turning_null_derivative(self):
        self.assertAlmostEqual(wave(1.,0.),2*gaussian(1.))
        self.assertAlmostEqual(wave(1.,.0001),wave(1.,0.),places=7)
        self.assertAlmostEqual((wave(1.00001,0.)-wave(.99999,0.))/.00002,0.,places=8)
        self.assertEqual(wave(2.,.5,BUMP),0.)
        self.assertEqual(wave(-2.,.5,BUMP),0.)

    def test_cosine_window_and_center_agree(self):
        u,v,tau=.7,.5,.6
        self.assertAlmostEqual(cosine_kernel(u,1.e-5,tau),cosine_kernel(u,0.,tau),places=7)
        self.assertAlmostEqual(cosine_kernel(u,v,1.e-5),wave(u-1.e-5,v)**2,places=8)
        self.assertTrue(cosine_kernel(u,v,v)<2.)

    def test_scale_shift_is_local(self):
        t,r,tau=.55,.45,.31
        v0=wave(t,r)**2
        d=log_integrand(t,r,tau,2.,v0)-log_integrand(t,r,tau,1.,v0)
        self.assertAlmostEqual(d,-exp(-tau)*expm1(-tau)*v0/tau,places=14)

    def test_finite_timelike_spectrum_and_no_timelike_extrapolation(self):
        self.assertAlmostEqual(timelike_potential(2.,0.,.5,1.),-2*pi*pi*exp(-1.))
        self.assertAlmostEqual(timelike_potential(2.,1.e-9,.5,1.),timelike_potential(2.,0.,.5,1.))
        with self.assertRaises(ValueError):
            timelike_potential(1.,1.,.5,1.)

    def test_energy_scaling_and_positive_dissipation(self):
        pump, produced=energy(1.,1.,1.)
        self.assertAlmostEqual(produced,.21296120150022926,places=14)
        self.assertGreater(pump,produced)
        self.assertEqual(energy(0.,1.,1.)[1],0.)
        self.assertAlmostEqual(energy(.5,1.,2.)[1],produced/8)
        p,q=energy(.5,1.,1.,lorentzian=True)
        self.assertAlmostEqual(q/p,1/256)

    def test_null_sample_keeps_positive_pump_exposure(self):
        s = .0005
        self.assertAlmostEqual(pump_sampled_null(1.,s,1.)/(16*exp(-1)*s*s),1.,places=5)
        self.assertAlmostEqual(vacuum_null_rms(s/2)/vacuum_null_rms(s),16.)
        self.assertAlmostEqual(gaussian_density(0.,0.,4.),32.)
        self.assertAlmostEqual(gaussian_density(1.,0.,4.),0.)
        self.assertLess(sum(weak_time_bounds(4.,.02,1.,1.e-6)),.002)
        with self.assertRaises(ValueError):
            vacuum_null_rms(0.)
