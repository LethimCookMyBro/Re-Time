import math
import unittest

from dirac_winding import (P, exit_alpha_min, local_loading, massive_log10_flare_bound,
                           mode, spectrum)


class TestDiracWinding(unittest.TestCase):
    def test_neutral_flat_normalization_and_trace(self):
        a = .07
        row = spectrum(a,0)
        self.assertAlmostEqual(row["scaled_rho"]*a*a/(2*P**2),-7*P**2/180,delta=7e-5)
        self.assertAlmostEqual(row["scaled_p_long"]/row["scaled_rho"],3.,delta=.00036)
        self.assertLess(abs(row["trace_residual"]),1e-10)
        self.assertEqual(row["zero_mode_fraction"],0.)

    def test_flux_zero_mode_and_mass_gap(self):
        base = spectrum(10.,100)
        self.assertAlmostEqual(base["scaled_null"],-100*P**2/6,places=11)
        self.assertLess(base["scaled_p_ang"],1e-35)
        mass = spectrum(10.,100,2.)
        self.assertLess(-mass["scaled_null"]/(-base["scaled_null"]),1.6e-7)
        self.assertLess(abs(mass["trace_residual"]),1e-12)

    def test_angular_and_radial_pressures_are_energy_derivatives(self):
        R,L,m,q = 1.4,3.1,.6,3
        h = 1e-4
        def E(r,l):
            return 2*spectrum(l/r,q,m*r)["scaled_rho"]/(P*l)
        row = spectrum(L/R,q,m*R)
        p_z = -(E(R,L+h)-E(R,L-h))/(2*h)*P*L*L/2
        p_a = -(E(R+h,L)-E(R-h,L))/(2*h)*P*L*R/4
        self.assertAlmostEqual(p_z,row["scaled_p_long"],delta=3e-8)
        self.assertAlmostEqual(p_a,row["scaled_p_ang"],delta=3e-8)
        self.assertLess(abs(row["trace_residual"]),1e-10)

    def test_holonomy_and_exit_budget(self):
        root = P*(1-1/math.sqrt(3))
        J,K,_,current = mode(0.,root)
        self.assertAlmostEqual(J+K,0.,places=14)
        self.assertGreater(current,0.)
        self.assertGreater(spectrum(2.,8,.5,theta=0.)["scaled_null"],0.)
        self.assertLess(spectrum(2.,8,.5)["scaled_null"],0.)
        a = exit_alpha_min()
        self.assertAlmostEqual(a,2*math.acosh(2))
        self.assertGreater(local_loading(spectrum(a,0),100.)["winding_flare"],0.)
        self.assertLess(massive_log10_flare_bound(10.,10**34,2e13,6e34),-4e12)
