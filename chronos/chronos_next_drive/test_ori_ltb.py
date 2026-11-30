from __future__ import annotations

import math
import unittest

from ori_ltb import Exterior, H2, QCUT, core_torus_expansions, evaluate, taper
from shell_front import bisect


class OriLTBTests(unittest.TestCase):
    def test_reject_invalid_vacuum_match(self):
        with self.assertRaises(ValueError):
            Exterior(65.,2.,r2=100.)
        with self.assertRaises(ValueError):
            Exterior(65.,0.)

    def test_matching_constraints_and_gradient(self):
        p=Exterior(65.,2.)
        self.assertEqual(float(taper(0)),1.)
        self.assertEqual(float(taper(1)),0.)
        self.assertGreater(float(taper(.3)),float(taper(.7)))
        self.assertLess(2*p.m2,p.r2)
        self.assertLess(2*QCUT,QCUT**3/27)
        for q in (QCUT,65.,65.5,66.,66.5,67.,69.,1e3,1e4,p.r2,p.r2+1):
            m,mp=p.mass(q)
            _,alpha,alphaq,e2=p.shell(q)
            self.assertGreaterEqual(mp,0.)
            self.assertLessEqual(mp*q/3,m+1e-6)
            self.assertLessEqual(alphaq,1e-13)
            self.assertGreaterEqual(e2,0.)
            self.assertAlmostEqual((2*m/q+e2)/(q*q/27),1.,places=14)
        self.assertEqual(p.mass(p.r2)[1],0.)
        for q in (65.5,66.,66.5):
            M,Mp=p.mass(q)
            h=1e-4
            self.assertLess(abs((p.mass(q+h)[0]-p.mass(q-h)[0])/(2*h)-Mp),3e-6)

    def test_fixed_time_derivative_and_exact_homogeneous_age(self):
        p=Exterior(65.,10.)
        a=.37
        self.assertAlmostEqual(p.integral(a,H2),2*math.sqrt(3)*(1-a**1.5),places=13)
        q=72.
        _,alpha,alphaq,_=p.shell(q)
        t=p.integral(a,alpha)
        rq=a+p.scale_gradient_factor(q,a,alpha,alphaq)/math.sqrt(a)
        def radius_at_same_age(label):
            alpha=p.shell(label)[1]
            return label*bisect(lambda x:p.integral(x,alpha)-t,.01,1.)
        dq=1e-3
        self.assertGreater(rq,a)
        self.assertAlmostEqual(rq,(radius_at_same_age(q+dq)-radius_at_same_age(q-dq))/(2*dq),places=7)

    def test_vacuum_horizon_match_and_initial_separator(self):
        p=Exterior(65.,2.)
        self.assertEqual(p.horizon_eq(math.log(1.1*p.r2),2*p.m2),0.)
        rc=evaluate(p,512)
        rd=evaluate(Exterior(65.,2.,order=64),1024)
        self.assertGreater(rc["initial_schwarzschild_separator_label_over_mu"],2*p.mass(65.)[0])
        self.assertGreater(rc["initial_separator_R_minus_2M_over_mu"],.5)
        self.assertLess(rc["front_end_label_over_mu"],p.r2)
        self.assertLess(abs(rc["front_end_label_over_mu"]-rd["front_end_label_over_mu"]),3e-5)
        self.assertLess(abs(rc["initial_schwarzschild_separator_label_over_mu"]-
                            rd["initial_schwarzschild_separator_label_over_mu"]),1e-6)

    def test_homogeneous_front_and_vacuum_core_trapping(self):
        r=evaluate(Exterior(76.,10.),128)
        self.assertAlmostEqual(r["front_end_label_over_mu"],QCUT+6*math.sqrt(3),places=9)
        self.assertAlmostEqual(r["front_end_dust_time_over_mu"],2*math.sqrt(3),places=12)
        theta_c=math.acosh(2)
        self.assertAlmostEqual(core_torus_expansions(theta_c)[0],0.,places=14)
        self.assertGreater(core_torus_expansions(1.30)[0],0.)
        self.assertTrue(all(x<0 for x in core_torus_expansions(1.35)))


if __name__=="__main__":
    unittest.main()

