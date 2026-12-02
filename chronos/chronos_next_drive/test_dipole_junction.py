import math
import unittest

from dipole_junction import cut_coefficients,cut_pair,normal_load,robin_transfer


class DipoleLoadTest(unittest.TestCase):
    def test_symmetric_static_and_small_s(self):
        for rho in (.2,.8,160.):
            x=math.atan(rho); E=1+3*rho*rho
            diag,off=normal_load(rho,0.)
            self.assertAlmostEqual(-2/(E*(x*E+3*rho)*math.hypot(1,rho))/off,1.,places=14)
            self.assertGreater(diag,abs(off))
            for n,c in zip(normal_load(rho,1.e-7),(diag,off)):
                self.assertAlmostEqual(n/c,1.,places=11)

    def test_nonstatic_against_independent_ivp(self):
        for rho,s in ((.6,.35),(1.2,2.)):
            x=math.atan(rho); ds=2*x/1000
            def force(x,v):
                C,Cp,S,Sp=v
                V=s*s+6/math.cos(x)**2
                return Cp,V*C,Sp,V*S
            v=(1.,0.,0.,1.)
            for j in range(1000):
                t=-x+j*ds
                a=force(t,v)
                b=force(t+ds/2,[q+ds*j/2 for q,j in zip(v,a)])
                c=force(t+ds/2,[q+ds*j/2 for q,j in zip(v,b)])
                d=force(t+ds,[q+ds*j for q,j in zip(v,c)])
                v=tuple(u+ds*(z+2*k+2*l+w)/6 for u,z,k,l,w in zip(v,a,b,c,d))
            C,_,S,Sp=v
            self.assertAlmostEqual(C/Sp,1.,places=9)
            diag,off=normal_load(rho,s)
            self.assertAlmostEqual(diag/(Sp/S*math.cos(x)),1.,places=8)
            self.assertAlmostEqual(off/(-math.cos(x)/S),1.,places=8)

    def test_nonpositive_branch_is_rejected(self):
        with self.assertRaises(ValueError):robin_transfer(2.,0.,10.)
        with self.assertRaises(ValueError):normal_load(1.,-1.)


class DipoleCutTest(unittest.TestCase):
    def test_extremal_rigid_and_adapted_target(self):
        r=1.0063; A=1.e-9
        N,g,p=cut_coefficients(r,1.,1.,1.)
        self.assertAlmostEqual(g,2-r,places=13)
        u,v=cut_pair(r,1.,1.,1.,A,0.)
        self.assertEqual(u,0.)
        self.assertAlmostEqual(v/p,-A,places=18)
        u,v=cut_pair(r,1.,1.,1.,A,-A*r*r)
        self.assertAlmostEqual(v/u,3/N,places=10)
        self.assertGreater(v/u,100.)

    def test_free_shape_two_end_boundary_residual(self):
        _,gamma,_=cut_coefficients(1.0063,1.,1.,1.)
        for s in (0.,.2,1.,4.):
            l,r=robin_transfer(160.,s,gamma)
            d,c=normal_load(160.,s)
            self.assertAlmostEqual((d-gamma)*l+c*r,1.,places=14)
            self.assertAlmostEqual(c*l+(d-gamma)*r,0.,places=21)
            self.assertGreater(r,0.)
            self.assertLess(r/l,1.e-10)

    def test_nontimelike_rejected(self):
        with self.assertRaises(ValueError):cut_coefficients(1.0063,1.01,1.,1.)
        with self.assertRaises(ValueError):cut_coefficients(1.0063,1.,1.,.95)


if __name__=='__main__':
    unittest.main()
