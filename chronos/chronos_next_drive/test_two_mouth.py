import math
import unittest

import numpy as np

from two_mouth import (PI, Sources, circuit, discrete_false_root, harmonic,
                        harmonic_shell, invert, shell_inversion, shell_source, steps)
from fermion_forcing import quadrature


def both(x):
    return np.column_stack((x,x))


class TwoMouthTests(unittest.TestCase):
    def test_r1_even_against_causal_convolution(self):
        def bump(t):
            x=np.clip(t/2,0,1)
            return (4*x*(1-x))**6
        def kernel(s):
            h=both(np.ones_like(s))
            c,*_=harmonic(0,(1,1),s,(0,0),h)
            return c*np.exp(-PI*s)[:,None]
        t,x=invert(.025,8192,24,4*PI,bump,kernel)
        nodes,weights=quadrature(48)
        def v(u):
            h=np.clip(u,0,2)/2
            t=h[:,None]*(1+nodes)
            return (2/(3*PI))*h*(bump(t)*(4-3*np.cos(u[:,None]-t))@weights)
        shift=v(t)-v(t-PI)
        exact=np.column_stack((shift+bump(t),shift+bump(t-PI)))
        self.assertLess(np.max(np.abs(x-exact)),2e-8)

    def test_trapezoid_short_run_separate_time_domain_oracle(self):
        def source(t,_):
            t=np.maximum(t,0)
            z=np.zeros((len(t),2))
            return Sources(z,z,both(t**4),both(4*t**3),both(24*t),z)
        errors=[]
        for n in (8,16,32):
            trace=steps(0,n,8,(1,1),source)
            t=trace.t
            integral=t**4-12*t**2+24*(1-np.cos(t))
            exact=-(2/(3*PI))*(t**4+3*integral)
            errors.append(float(np.max(np.abs(trace.y[:,:,0]-exact[:,None]))))
        self.assertLess(errors[1]/errors[0],.28)
        self.assertLess(errors[2]/errors[1],.28)

    def test_coordinate_relabel_removes_apparent_loop_shift(self):
        delta,_,b,_=circuit(3)
        def source(t,_):
            def g(x,n):
                return 1e-5*math.factorial(5)/math.factorial(5-n)*np.maximum(x,0)**(5-n)
            l=-g(t,1)
            r=-g(t,3)
            h=[both(g(t+delta,n)-g(t,n)) for n in (0,1,3)]
            return Sources(both(l),both(r),*h,np.zeros((len(t),2)))
        errors=[]
        for n in (8,16,32):
            trace=steps(3,n,9,(1.2,.8),source)
            self.assertGreater(np.max(np.abs(trace.common)),.3)
            self.assertLess(np.max(np.abs(trace.stress)),1e-13)
            errors.append(float(np.max(np.abs(trace.proper))))
        self.assertLess(errors[-1],errors[0]/14)
        self.assertLess(errors[-1],1e-5)

    def test_dark_receipts_before_physical_source_even_if_launch_earlier(self):
        delta,p,_,_=circuit(3)
        start=2*PI/7
        def source(t,_):
            x=np.maximum(t+delta-start,0)
            z=np.zeros_like(t)
            col=lambda y:np.column_stack((y,z))
            return Sources(col(z),col(z),col(x**4),col(4*x**3),col(24*x),col(z))
        trace=steps(3,32,7,(1,1),source)
        self.assertEqual(np.max(np.abs(trace.stress[trace.t<start])),0)
        launches=trace.t[:len(trace.proper)]
        self.assertGreater(abs(trace.proper[0,0]),0)
        self.assertGreater(launches[0]+p,start)

    def test_rejected_discretization_false_growing_root(self):
        x,y=discrete_false_root(2),discrete_false_root(8)
        for r in (x,y):
            self.assertGreater(r["real"],0)
            self.assertLess(r["discrete_residual"],1e-12)
            self.assertGreater(r["continuous_residual"],1e-4)
        self.assertAlmostEqual(x["real"],.04120221847,places=9)
        self.assertAlmostEqual(y["real"],.01058768580,places=9)

    def test_parity_solver_satisfies_unreduced_asymmetric_rows_with_j(self):
        delta,p,b,k=circuit(3)
        d=(1.2,.8)
        h=np.array([.15,-.32])
        lam=np.array([.33,.23])
        j=np.array([.12,.41])
        for s in (.013+.01j,.17+1.2j,.02+7j):
            _,_,r,v,a=harmonic(3,d,s,lam,h,j)
            rhs=-s*(s*s+b)*(np.exp(-delta*s)*(v[::-1]+h)-v)
            np.testing.assert_allclose((-np.expm1(-p*s))*r,rhs,rtol=1e-12,atol=1e-13)
            jt=PI*s*(s*s+1)*a
            matter=k*(-r+np.exp(-PI*s)*r[::-1])
            self.assertLess(np.max(np.abs(jt+matter-j)/(np.abs(jt)+np.abs(matter)+np.abs(j))),8e-15)

    def test_shell_harmonic_two_clock_norms_and_finite_receipt(self):
        src=shell_source()
        common,proper,*_=harmonic_shell(src,1j*src.omega)
        p=circuit(3)[1]
        self.assertAlmostEqual(abs(common[0])/p/1e-15,1.710111967,places=6)
        self.assertAlmostEqual(abs(proper[0])/p/1e-15,8.289885182,places=6)
        self.assertAlmostEqual(abs(proper[0])/abs(proper[1]),1,places=10)
        start=30*PI
        t,x=shell_inversion(src,.6,2**17,26,start,start+2*src.rise+15*PI)
        self.assertLess(np.max(np.abs(x[t<start,:4])),1e-26)
        self.assertGreater(np.min(x[:,2]),-2.20e-14)
        self.assertGreater(np.max(x[:,2]),3.70e-14)
        self.assertGreater(p+np.min(x[:,2]),4.48)


if __name__=="__main__":
    unittest.main()
