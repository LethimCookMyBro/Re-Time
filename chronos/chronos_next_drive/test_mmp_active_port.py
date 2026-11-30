import math
import unittest

import numpy as np

from mmp_active_port import (DURATION, FRONT, XB, exact_scalar, exact_uniform,
                             ferrers, force_tail_bound, front_amplitude, observations, solve)


class ActiveMMPPortTests(unittest.TestCase):
    def test_exact_riemann_branch_and_front_slope(self):
        a,b = -.25,.30
        t = 1.2
        z = (math.cos(t)-math.sin(a)*math.sin(b))/(math.cos(a)*math.cos(b))
        self.assertEqual(float(ferrers(0.,t,a,b)),1.)
        self.assertAlmostEqual(float(ferrers(math.sqrt(2.),t,a,b)),z,places=14)
        h = 1e-5
        calc = lambda eps:float(ferrers(.9,b-a+eps,a,b))-1.
        slope = (4*calc(h)-calc(2*h))/(4*h)
        self.assertAlmostEqual(slope,-.9**2*(math.tan(b)-math.tan(a))/4,delta=5e-10)
        with self.assertRaises(ValueError):
            ferrers(.9,.1,a,b)
        with self.assertRaises(ValueError):
            ferrers(.9,math.pi,a,b)

    def test_independent_characteristic_rectangle(self):
        def rectangle(n):
            hu,hv = .65/n,1.75/n
            a = np.ones(n+1)
            for i in range(1,n+1):
                b = np.ones(n+1)
                for j in range(1,n+1):
                    x = -.25+((j-.5)*hv-(i-.5)*hu)/2
                    pf = .73*hu*hv/(8*math.cos(x)**2)
                    b[j] = a[j]+b[j-1]-a[j-1]-pf*(a[j]+b[j-1])
                a = b
            return a[-1]
        exact = float(ferrers(math.sqrt(.73),1.2,-.25,.30))
        self.assertLess(abs(rectangle(64)-exact),2e-6)
        self.assertLess(abs(rectangle(128)-exact),abs(rectangle(64)-exact)/3.95)

    def test_scalar_and_uniform_coupled_analytic_controls(self):
        self.assertEqual(exact_scalar(FRONT-.01,XB,.9),0.)
        for port,exact in (('scalar',lambda t:exact_scalar(t,XB,.9)),('uniform',lambda t:exact_uniform(t,.9))):
            errors=[]
            for n in (240,480):
                x,t,y,_ = solve(n,.9,port=port)
                h = t[1]
                i = round((XB-x[0])/h)
                errors.append(max(abs(y[round(v/h),i,0]-exact(v)) for v in (1.2,1.35,1.5,1.65)))
            self.assertLess(errors[1],errors[0]/3.6)

    def test_actuator_work_and_common_precursor(self):
        pos = solve(240,.9)
        neg = solve(240,.9,sign=-1)
        self.assertEqual(np.max(abs(pos[2]+neg[2])),0.)
        self.assertEqual(pos[3]['work'],neg[3]['work'])
        self.assertGreater(pos[3]['work'],0.)
        self.assertLess(pos[3]['relative_work_residual'],1e-10)
        self.assertGreater(pos[3]['peak_force_on_static_beta'],0.)
        self.assertEqual(solve(240,.9,port='uniform')[3]['peak_force_on_static_beta'],0.)
        self.assertEqual(float(np.max(abs(solve(240,.9,sign=0)[2]))),0.)

    def test_current_and_focusing_do_not_create_a_premature_front(self):
        out = observations(solve(960,.9))
        self.assertEqual(out['prefront_max'],0.)
        self.assertGreater(out['peak_current'],1e-5)
        self.assertGreater(out['excess_affine_null_integral'],out['singlet_affine_null_integral'])
        self.assertGreater(out['singlet_affine_null_integral'],0.)
        self.assertAlmostEqual(out['early_field_over_offset6']/front_amplitude(.9),1.,delta=.07)
        self.assertEqual(observations(solve(240,0.))['peak_current'],0.)

    def test_compact_force_spectrum_against_analytic_tail(self):
        def raw(omega):
            k = DURATION*omega
            return DURATION*np.exp(-.5j*k)*np.sinc(k/(2*math.pi))
        omega = np.linspace(0.,1000.,20001)
        a = 2*math.pi/DURATION
        norm = 35*DURATION/128
        spec = abs(3/8*raw(omega)-.25*(raw(omega-a)+raw(omega+a))
                   +(raw(omega-2*a)+raw(omega+2*a))/16)**2/(math.pi*norm)
        self.assertAlmostEqual(float(np.trapezoid(spec,omega)),1.,places=10)
        for q in (4096,65536):
            cut = omega>math.sqrt(q+1.)
            self.assertLess(float(np.trapezoid(spec[cut],omega[cut])),force_tail_bound(q))
