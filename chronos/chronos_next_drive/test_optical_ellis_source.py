import unittest

import numpy as np

from compensated_smooth_source import invariants, required_stress
from optical_ellis_source import (
    CRITICAL_END, END, K, ellis, first_order, optical_family, optical_tail, threshold, time_lapse,
)


class OpticalEllisTests(unittest.TestCase):
    def test_two_end_zero_mode_matches_independent_ode(self):
        def rhs(x,y):
            return np.array([y[1],2*y[0]/(3*(1+x*x)**2)])
        h=.0125
        x=0.
        y=np.array([threshold(0.),np.cos(K*END)])
        for _ in range(960):
            a=rhs(x,y)
            b=rhs(x+h/2,y+h*a/2)
            c=rhs(x+h/2,y+h*b/2)
            d=rhs(x+h,y+h*c)
            y+=h*(a+2*b+2*c+d)/6
            x+=h
        self.assertAlmostEqual(y[0],np.hypot(x,1.)*threshold(np.arctan(x)),places=7)
        self.assertEqual(threshold(-END),0.)
        self.assertGreater(optical_family(END)["left_zero_solution_slope"],1.)

    def test_scalar_flat_not_vacuum_tail(self):
        t=np.arctan(np.array([0.,1.,10.,10000.]))
        n,r,q=ellis(t)
        status=optical_family(END)
        b=status["lapse_tail_over_a"]
        np.testing.assert_allclose(invariants(q)[0],0.,atol=5e-16)
        self.assertAlmostEqual(status["mass_gap_over_a"],2*b)
        rho,pr,pt=required_stress(q)
        np.testing.assert_allclose(np.array([rho[-1],pr[-1],pt[-1]])*r[-1]**3,
                                   [0.,-4*b,2*b],atol=3e-4)

    def test_quicker_trace_decays_but_tensor_does_not(self):
        _,r,q=ellis(np.arctan(1e3),fast_tail=True)
        rho,pr,pt=required_stress(q)
        self.assertLess(abs(r**4*(-rho+pr+2*pt)),1e-5)
        np.testing.assert_allclose(r**4*np.array([rho,pr,pt]),[-1/3,1/3,-1/3],atol=5e-6)

    def test_closed_form_order_reduction_slope(self):
        for n in (16,64):
            row=first_order(n)
            self.assertAlmostEqual(row["lapse_tail_derivative_per_chi"],-1/1440,places=14)
            self.assertLess(row["lapse_center_derivative_per_chi"],0.)
            self.assertGreater(row["formal_linear_zero_chi"],1000.)

    def test_mass_deformed_family_and_invalid_lapse(self):
        for t in np.linspace(.01,CRITICAL_END-.01,101):
            row=optical_family(t)
            self.assertGreater(row["mass_gap_over_a"],0.)
            self.assertGreater(row["left_zero_solution_slope"],0.)
            self.assertAlmostEqual(time_lapse(t,t),1.)
        with self.assertRaises(ValueError):
            optical_family(CRITICAL_END)

    def test_optical_tail_reduces_to_schwarzschild(self):
        R=1e4
        M=3.
        s=R/np.sqrt(1-2*M/R)
        p=optical_tail(M,0)
        exact=(1-3*M/R)**2/(1-2*M/R)
        self.assertAlmostEqual(1+sum(c/s**n for n,c in enumerate(p,1)),exact,places=12)
        self.assertEqual(optical_tail(0.,.25),(0.,0.,0.))


if __name__=="__main__":
    unittest.main()
