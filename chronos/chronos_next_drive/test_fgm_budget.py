import math
import unittest

import numpy as np

from fermion_forcing import quadrature
from fgm_budget import (Dihole, angular_green, frozen_dwell, log_opening, run,
                        throat_cut_time, tortoise, uniform_limit)


class FgmTests(unittest.TestCase):
    def test_exact_axial_antiderivative_against_full_metric(self):
        d=Dihole(1,100,.6,.998)
        nodes,w=quadrature(96)
        for z in (55,96,97):
            f,n=d.field(0,z*nodes)
            np.testing.assert_allclose(f,d.axis_f(z*nodes),rtol=5e-14)
            np.testing.assert_allclose(f*n,np.full_like(f,1/d.alpha),rtol=5e-14)
            self.assertAlmostEqual(d.axis_time(-z,z),z*np.dot(w,n),places=10)
        r=(d.a-d.b)
        _,n=d.field(0,r-1e-5)
        self.assertAlmostEqual(2*d.surface_gravity*1e-5*n,1,delta=2e-5)
        with self.assertRaisesRegex(ValueError,"horizons"):
            d.axis_time(-r,r)

    def test_neutral_limit_and_off_axis_optical_control(self):
        rho,z,m,a=2.3,5,1,10
        d=Dihole(m,a,m,.999)
        p=np.hypot(rho,z+a+m)+np.hypot(rho,z+a-m)
        q=np.hypot(rho,z-a-m)+np.hypot(rho,z-a+m)
        self.assertAlmostEqual(float(d.field(rho,z)[0]),(p-2*m)/(p+2*m)*(q-2*m)/(q+2*m),places=13)
        nominal=run()["nominal"]
        self.assertGreater(nominal["trial_return_times"][0]-nominal["shortest_examined_return"],.003)
        self.assertLess(nominal["max_32_64_node_time_difference"],1e-10)

    def test_area_embedding_invariant_under_length_rescaling(self):
        first=log_opening(1,.6,110,.4,1e-8)
        self.assertAlmostEqual(log_opening(7,4.2,770,.4,49e-8),first,places=12)

    def test_tortoise_gauge_and_cut_translation(self):
        k,w=.234,-46
        A,B=tortoise(1,.6,4),tortoise(1,.6,8)
        T=throat_cut_time(k,w,A,B)
        self.assertAlmostEqual(throat_cut_time(k,w+17*k,A+17,B+17),T,places=12)
        d=Dihole(1,100,.6,.998)
        x0=110
        axial=lambda z: throat_cut_time(k,w,x0-d.axis_time(0,z),x0-d.axis_time(0,z))+d.axis_time(-z,z)
        self.assertAlmostEqual(axial(93),axial(96),places=12)

    def test_angular_helmholtz_and_positive_pulse_closure(self):
        for theta in (.4,1.1,2.3):
            beta,h=.75,1e-4
            x=angular_green(beta,theta)
            mid=(angular_green(beta,theta+h)+angular_green(beta,theta-h)-2*x)/h**2
            grad=(angular_green(beta,theta+h)-angular_green(beta,theta-h))/(2*h)
            self.assertAlmostEqual(mid+grad/math.tan(theta),beta*x,places=6)
        a,b,c=(uniform_limit(.75,t) for t in (.4,math.pi/2,math.pi))
        self.assertTrue(a>1>b>c>0)
        self.assertAlmostEqual(c,math.pi*.75/math.cosh(math.pi*math.sqrt(.5)),places=13)

    def test_frozen_dwell_is_only_a_conditional_sign_control(self):
        q=.99
        d=frozen_dwell(1,math.log(2)-20,q,0,0,40,1.25)
        self.assertAlmostEqual(d["z_over_w"],1/1.99)
        self.assertAlmostEqual(d["critical_dwell"],8063.747487427,places=8)
        self.assertAlmostEqual(d["zero_dwell_margin"]-8200*(1-q)/q,-1.376288005788,places=8)
        self.assertGreater(d["relative_stationary_HH_chiral_mismatch"],0)


if __name__=="__main__":
    unittest.main()
