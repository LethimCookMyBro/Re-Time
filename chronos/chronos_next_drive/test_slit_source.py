import math
import unittest

import numpy as np

from slit_source import (CHOICE, EMIT_U, EMIT_V, PREP, RADIUS, READ, RELAY_U,
                         RELAY_V, STATION, WIDTH, cap, echo, electric_branch,
                         trace_to_prep, trial)


def at_uv(u,v,bit=1,relay=True):
    return trial((u+v)/2,(v-u)/2,bit,relay)


class TestSlitSource(unittest.TestCase):
    def test_distinct_events_and_uncut_echo(self):
        S,I,O,M,R = echo()
        self.assertEqual(S[1],R[1])
        self.assertEqual(R[0]-S[0],-3/16)
        self.assertGreater(M[0],O[0])
        self.assertEqual(I[1],O[1])
        self.assertEqual(echo(glued=False)[-1][0]-S[0],29/16)
        for P,Q in ((S,I),(O,M),(M,R)):
            self.assertEqual(Q[0]-P[0],abs(Q[1]-P[1]))
            self.assertTrue(all(cap(*z)[0]==1 for z in np.linspace(P,Q,101)))

    def test_horizon_backward_footpoints(self):
        eps=2**-18
        t=-3/4
        for s in (-1,1):
            legs,foot=trace_to_prep(t+s*eps,STATION,1)
            self.assertEqual(foot,-s*eps-(2 if s>0 else 0))
            self.assertEqual(len(legs),2 if s>0 else 1)
            self.assertEqual(len(trace_to_prep(t+s*eps,STATION,-1)[0]),1)
            self.assertEqual(len(trace_to_prep(t+s*eps,STATION,1,False)[0]),1)
        with self.assertRaises(ValueError):
            trace_to_prep(t,STATION,1)

    def test_relay_characteristics_give_two_full_moments_plus_volterra(self):
        ua,ub=RELAY_U-WIDTH,RELAY_U+WIDTH
        va,vb=RELAY_V-WIDTH,RELAY_V+WIDTH
        def right_measure(u,v):
            t,x=(u+v)/2,(v-u)/2
            return sum(max(0.,min(vb,s[0]+s[1])-max(va,z[0]+z[1]))
                       for s,z in trace_to_prep(t,x,1)[0]
                       if ua<s[0]-s[1]<ub)
        def integrate(fn,a,b):
            cuts=sorted({a,b,*(z for z in (ua,ub,ua-2,ub-2,-2.,0.) if a<z<b)})
            return sum((r-l)*fn((l+r)/2) for l,r in zip(cuts,cuts[1:]))
        self.assertAlmostEqual(integrate(lambda t:right_measure(t,t),-1.,1.),(2*WIDTH)**2)
        for u,v in ((RELAY_U,RELAY_V),(ua+WIDTH/4,vb-WIDTH/4)):
            t,x=(u+v)/2,(v-u)/2
            seen=sum(integrate(lambda z:right_measure(z,s[0]+s[1]),e[0]-e[1],s[0]-s[1])
                     for s,e in trace_to_prep(t,x,-1)[0])
            self.assertAlmostEqual(seen,2*(2*WIDTH)**2+(u-ua)*(v-va),places=15)

    def test_seam_pulses_come_from_a_fixed_reciprocal_relay(self):
        for b in (0,1):
            self.assertEqual(trial(READ,STATION,b)[0],(0.,float(b)))
            self.assertEqual(trial(READ,STATION,b,False)[0],(0.,0.))
            for x in np.linspace(-5,5,101):
                self.assertEqual(trial(PREP,float(x),b)[0],(0.,0.))
        self.assertLess(READ,CHOICE)
        self.assertGreater((EMIT_U+EMIT_V)/2-CHOICE-2*WIDTH,math.pi*RADIUS)
        for x in (3/8,3/8+WIDTH/8,3/4,3/4-WIDTH/8):
            d=2**-23
            # Extrapolate to the banks separately; the continuation matches values and jets.
            left=np.array([trial(1-i*d,x,1)[0] for i in (1,2,3)])
            right=np.array([trial(-1+i*d,x,1)[0] for i in (1,2,3)])
            np.testing.assert_allclose(3*left[0]-3*left[1]+left[2],3*right[0]-3*right[1]+right[2],atol=2e-12)
            np.testing.assert_allclose((left[0]-left[1])/d,(right[1]-right[0])/d,atol=.006)

    def test_actual_wave_operator_and_reciprocity(self):
        for u,v in ((EMIT_U, EMIT_V+WIDTH/2), (RELAY_U+WIDTH/2, RELAY_V+WIDTH/4),
                    (RELAY_U-WIDTH/3,RELAY_V), (READ-STATION+WIDTH/4,READ+STATION)):
            y,j,m,box=at_uv(u,v)
            a,b,c=m
            M=np.array([[a,b],[b,c]])
            np.testing.assert_allclose(np.array(j)+M@y,box,atol=2e-12)
            self.assertEqual(m,at_uv(u,v,0)[2])
            d=2**-19
            f=lambda i,k:np.array(at_uv(u+i*d,v+k*d)[0])
            approx=-(f(1,1)-f(-1,1)-f(1,-1)+f(-1,-1))/d**2
            np.testing.assert_allclose(approx,box,atol=.001,rtol=2e-7)

    def test_curvature_source_and_degenerate_constitutive_branch(self):
        r=.01
        Kx=cap(1.,1.+r)[1]
        Kt=cap(1.+r,1.)[1]
        self.assertTrue(math.isclose(Kx,-Kt,rel_tol=1e-14))
        self.assertNotEqual(Kx,0.)
        self.assertEqual(cap(2.,2.),(1.,0.))
        displacements=[]
        for K in (Kt,Kx,0.):
            _,D,rho,p=electric_branch(K)
            self.assertEqual(D,1.)
            self.assertEqual(rho,RADIUS**-2)
            self.assertAlmostEqual(p,-K,places=10)
            displacements.append(electric_branch(K,kinetic=1e-3)[1])
        self.assertEqual(len(set(displacements)),3)
