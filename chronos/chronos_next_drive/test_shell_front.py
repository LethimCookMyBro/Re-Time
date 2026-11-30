import math
import unittest

import numpy as np

from shell_front import bisect, dust_echo, inside_clock_control, lapse, run, weak_harmonic


def tortoise(m,q,r):
    if abs(q)==m:
        return r+2*m*math.log(r-m)-m*m/(r-m)
    d=math.sqrt(m*m-q*q)
    a,b=m+d,m-d
    return r+(a*a*math.log(r-a)-b*b*math.log(r-b))/(2*d)


class ShellFrontTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results=run()

    def test_two_physical_dust_trajectories_and_both_comparators(self):
        for event in self.results["dynamic"]:
            lower=event["station_proper_light_RN"]
            upper=event["station_proper_heavy_RN"]
            shell=event["station_proper_shell"]
            self.assertGreater(shell,lower+event["strict_lower_delay_bound"])
            self.assertLess(shell,upper)
            self.assertGreater(event["strict_lower_delay_bound"],0)
            self.assertLess(abs(event["junction_front_residual"]),2e-12)
            for m,elapsed in ((1,lower),(1.2,upper)):
                exact=2*math.sqrt(lapse(m,1,160))*(tortoise(m,1,160)-tortoise(m,1,50))
                self.assertAlmostEqual(elapsed,exact,places=11)
        self.assertLess(self.results["max_24_64_node_echo_disagreement"],2e-12)

    def test_units_and_out_of_domain(self):
        args=(1,1,.2,.2,50,100,160)
        t=dust_echo(*args,-1)["station_proper_shell"]
        scaled=dust_echo(*(3*x for x in args),-1)["station_proper_shell"]
        self.assertAlmostEqual(scaled,3*t,places=10)
        with self.assertRaisesRegex(ValueError,"horizons"):
            dust_echo(1,1,.2,.2,1.5,100,160,-1)
        with self.assertRaisesRegex(ValueError,"crossed"):
            dust_echo(1,1,.2,.16,5.5,6,10,-1)

    def test_harmonic_zero_frequency_limits_to_static_echo_change(self):
        m,q,dm,a,r,b=1,1,.2,50,100,160
        def elapsed(R):
            alpha=math.sqrt(lapse(m+dm,q,R)/lapse(m,q,R))
            interior=(tortoise(m,q,R)-tortoise(m,q,a))/alpha
            exterior=tortoise(m+dm,q,b)-tortoise(m+dm,q,R)
            return 2*math.sqrt(lapse(m+dm,q,b))*(interior+exterior)
        eps=1e-2
        finite=abs(elapsed(r+eps)-elapsed(r-eps))/(2*eps)
        inner=tortoise(m,q,r)-tortoise(m,q,a)
        analytic=weak_harmonic(m,q,dm,r,a,b,1/r,0,inner)
        self.assertAlmostEqual(finite,analytic["station_proper_echo_amplitude"],places=10)
        self.assertIsNone(analytic["coordinate_clock_phase_amplitude"])
        self.assertAlmostEqual(self.results["weak_harmonic"]["station_proper_echo_amplitude"],
                               .0004,places=11)

    def test_inside_clock_is_a_sign_inversion_control_not_a_past_return(self):
        ref,test=inside_clock_control(2,.2),inside_clock_control(1,.2)
        self.assertGreater(test["infinity_elapsed"],ref["infinity_elapsed"])
        self.assertGreater(test["station_proper_elapsed"],0)
        self.assertLess(test["station_proper_elapsed"],ref["station_proper_elapsed"])

    def test_harmonic_against_direct_moving_crossing(self):
        # Prescribed motion checks junction kinematics, not the equation of state.
        m,a,r,b,omega,emit=.25,1,3,7,.2,.7
        x,w=np.polynomial.legendre.leggauss(32)
        def outside(R):
            return b-R+2*m*math.log((b-2*m)/(R-2*m))
        def echo(eps):
            def R(t):
                return r+eps*np.cos(omega*t)
            def alpha(t):
                f=1-2*m/R(t)
                v=-eps*omega*np.sin(omega*t)
                u2=v*v*f/(f*f-v*v)
                return f*np.sqrt((1+u2)/(f+u2))
            t1=bisect(lambda t:t-emit-outside(R(t)),emit,emit+20)
            def match(t):
                h=(t-t1)/2
                return h*np.dot(w,alpha((t+t1)/2+h*x))-R(t1)-R(t)+2*a
            t3=bisect(match,t1,t1+20)
            return math.sqrt(1-2*m/b)*(t3+outside(R(t3))-emit)
        midpoint=emit+outside(r)+(r-a)/math.sqrt(1-2*m/r)
        amplitude=weak_harmonic(0,0,m,r,a,b,1/r,omega,r-a)["station_proper_echo_amplitude"]
        slope=-(echo(1e-4)-echo(-1e-4))/(2e-4)
        self.assertAlmostEqual(slope,amplitude*math.cos(omega*midpoint),places=9)


if __name__=="__main__":
    unittest.main()
