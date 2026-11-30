import math
import unittest

import numpy as np

from fermion_forcing import (B, TAU, ShellLeg, envelope,
                             exact_subharmonic_control, nonresonant_bound,
                             retarded, rn_span, run, source_case)
from shell_front import bisect


class RetardedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=run()

    def test_shell_local_front_and_all_time_linear_bound(self):
        leg,omega,rise=source_case()
        self.assertGreater(leg.remainder,0)
        for in_first in (True,False):
            for t in (-0.1,0,.002):
                self.assertEqual(retarded(t,leg,omega,rise,in_first),0)
        bound=self.data["proved_uniform_first_order_stress_ratio"]
        self.assertLess(bound,4.1e-16)
        self.assertLess(max(self.data["peak_sampled_stress_ratio"]),bound)
        self.assertGreater(self.data["peak_sampled_chiral_imbalance_ratio"],0)
        self.assertLess(self.data["max_8_16_node_difference"],1e-28)
        with self.assertRaisesRegex(ValueError,"resonant"):
            nonresonant_bound(leg,TAU,rise)

    def test_fundamental_memory_but_only_second_harmonic_grows_linearly(self):
        one,two=(self.data["synthetic_linear_resonance_checks"][str(h)] for h in (1,2))
        self.assertNotEqual(one["first_sample"],0)
        self.assertEqual(one["three_single_lap_increments"],[0,0,0])
        self.assertGreater(abs(two["increment_from_forcing"]),1e-16)
        for difference in two["three_single_lap_increments"]:
            self.assertAlmostEqual(difference/two["increment_from_forcing"],1,places=12)

    def test_linear_retarded_sum_against_nonlinear_schwarzian_transport(self):
        omega,rise,t=1.3,2,5.31
        leg=ShellLeg(0,0,1,0)
        q0=B/2
        def exact(eps):
            u=t
            jumps=[]
            while u>0:
                prev=bisect(lambda z:z+1+eps*envelope(z,rise)*math.cos(omega*z)-u,
                            u-1-2*abs(eps),u-1+2*abs(eps))
                d=[float(envelope(prev,rise,k)) for k in range(4)]
                c,s=math.cos(omega*prev),math.sin(omega*prev)
                gp=1+eps*(d[1]*c-omega*d[0]*s)
                gpp=eps*((d[2]-omega**2*d[0])*c-2*omega*d[1]*s)
                gppp=eps*((d[3]-3*omega**2*d[1])*c+(omega**3*d[0]-3*omega*d[2])*s)
                jumps.append((gp,gppp/gp-1.5*(gpp/gp)**2))
                u=prev
            q=q0
            for gp,sch in reversed(jumps):
                q=(q-sch)/gp**2
            return 1-q/q0
        eps=1e-4
        derivative=(exact(eps)-exact(-eps))/(2*eps)
        self.assertAlmostEqual(derivative,retarded(t,leg,omega,rise,True),places=6)

    def test_exact_two_step_subharmonic_recurrence(self):
        result=exact_subharmonic_control()
        w,e=result["dimensionless_frequency"],result["epsilon"]
        q=B/2
        for j in range(800):
            gprime=1+e*w*(-1)**j
            sch=-e*w**3*(-1)**j/gprime
            q=(q-sch)/gprime**2
        predicted=result["delta_T_over_abs_static_at_two_n_laps"]["400"]
        self.assertAlmostEqual((1-q/(B/2))/predicted,1,places=11)
        self.assertEqual(abs(math.sin(w/2)),1)
        self.assertGreater(result["minimum_lap_lower_bound"],0)
        self.assertGreater(predicted,4e4)

    def test_both_leg_kernels_against_moving_crossing(self):
        m,r,a,b,P,w,emit=.25,3,1,7,11,.2,.7
        fp=1-2*m/r
        alpha=math.sqrt(fp)
        L,X=(r-a)/alpha,rn_span(m,0,r,b)
        leg=ShellLeg(L/P,X/P,(alpha-1)/(fp*P),m/(r*r*fp))
        x,weights=np.polynomial.legendre.leggauss(24)
        def actual(eps,in_first):
            def R(t):
                return r+eps*np.cos(w*t)
            def integral(lo,hi):
                half=(hi-lo)/2
                ts=(hi+lo)/2+half*x
                f=1-2*m/R(ts)
                v=-eps*w*np.sin(w*ts)
                u2=v*v*f/(f*f-v*v)
                return half*np.dot(weights,f*np.sqrt((1+u2)/(f+u2)))
            if in_first:
                cross=bisect(lambda t:t-emit-rn_span(m,0,float(R(t)),b),emit,emit+10)
                arrival=bisect(lambda t:integral(cross,t)-R(cross)+a,cross,cross+10)
                return arrival+P*leg.remainder
            start=emit+P*leg.remainder
            cross=bisect(lambda t:integral(start,t)-R(t)+a,start,start+10)
            return cross+rn_span(m,0,float(R(cross)),b)
        eps=1e-4
        for direction in (True,False):
            slope=(actual(eps,direction)-actual(-eps,direction))/(2*eps*P)
            static=leg.path(lambda z:np.cos(w*P*z),emit/P,direction)
            self.assertAlmostEqual(slope,static,places=9)


if __name__=="__main__":
    unittest.main()
