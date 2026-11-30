import math
import unittest

import numpy as np

from mmp_squeezed_pump import coefficients, finite_tube_floor, solve, tube_variance


class SqueezedPumpTests(unittest.TestCase):
    def test_static_unforced_counterterm_and_ward_reference(self):
        z = solve(39,0.,center=1.52)
        self.assertEqual(z['work'],0.)
        self.assertLess(abs(z['total_mean']),1e-10)
        self.assertLess(z['target_occupation'],1e-22)
        self.assertGreater(z['static_hessian_min'],0.)
        self.assertAlmostEqual(z['target_sd'],z['vacuum_sd'],places=9)

    def test_free_basis_bogoliubov_for_exact_constant_mass_quench(self):
        w,w1,t = 1.2,1.7,.41
        c,s = math.cos(w1*t),math.sin(w1*t)
        q,p = 1/math.sqrt(2*w),-1j*math.sqrt(w/2)
        a,b = coefficients(np.array([w]),np.array([[c*q+s*p/w1]]),np.array([[-w1*s*q+c*p]]),t)
        phase = np.exp(1j*w*t)
        self.assertAlmostEqual(b[0,0],.5j*phase*(w/w1-w1/w)*s,places=14)
        self.assertAlmostEqual(abs(a[0,0])**2-abs(b[0,0])**2,1.,places=14)

    def test_quantum_tube_uses_complex_wick_and_symplectic_floor(self):
        a = np.array([[1.],[-1j]])/math.sqrt(2.)
        self.assertAlmostEqual(tube_variance(a,np.ones(2)),0.,places=14)
        self.assertAlmostEqual(finite_tube_floor(a,np.ones(2),1.),0.,places=14)
        self.assertAlmostEqual(tube_variance(a[:1],np.ones(1)),.5,places=14)
        self.assertAlmostEqual(finite_tube_floor(a[:1],np.ones(1),.5),-.5,places=14)

    def test_first_born_difference_scales_quadratically(self):
        a,b = (solve(59,i,center=1.52) for i in (.5,.25))
        self.assertAlmostEqual(a['born8_norm']/b['born8_norm'],2.,delta=.03)
        self.assertAlmostEqual(a['born8_error']/b['born8_error'],4.,delta=.2)
        self.assertLess(a['canonical_residual'],1e-10)

    def test_negative_tube_is_not_a_controlled_pump(self):
        z = solve(79,-8.,center=1.52)
        self.assertEqual(z['chosen_center'],1.52)
        self.assertGreater(z['pump_null'],0.)
        self.assertLess(z['total_mean'],-.003)
        self.assertGreater(z['disjoint_later_max_total'],0.)
        self.assertGreater(z['target_mean'],z['finite_target_floor'])
        self.assertLess(abs(z['total_mean'])/z['target_sd'],2e-4)
        self.assertLess(z['max_pump_occupation'],.01)
        self.assertLess(z['before_cone_pad'],1e-8)
        self.assertGreater(z['free_target_e'],0.)

    def test_work_balance_refines_in_time(self):
        a,b,c = (solve(59,-4.,r,1.52) for r in (.4,.2,.1))
        self.assertLess(c['max_energy_work_error'],b['max_energy_work_error']/3.5)
        self.assertLess(abs(b['total_mean']-c['total_mean']),abs(a['total_mean']-b['total_mean'])/3.5)
