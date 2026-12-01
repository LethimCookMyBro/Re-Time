import unittest

import numpy as np

from esgb_throat import example, fields, local_replay, mixing_identity, normal_system, reduced_action, solve_jet


class EsGBThroatTest(unittest.TestCase):
    def test_vacuum_angular_and_radial_failure(self):
        y,m=example(.7,0.)
        dd=solve_jet(y,m)
        C,(F,G,H)=fields(y,dd,m)
        np.testing.assert_allclose(C,0.,atol=1e-14)
        np.testing.assert_allclose(dd[:2],[1.,0.],atol=1e-14)
        np.testing.assert_allclose([F,G,H],[2.04,-.04,1.],atol=1e-14)
        self.assertLess(G/F,0.)
        self.assertLess(G/H,0.)

    def test_exponential_throat_independent_jet(self):
        def m(phi):
            f=.1*np.exp(-phi)
            return -f,f,0.,0.
        y=np.array([1.,1.,0.,0.,-25/8,1.])
        dd=solve_jet(y,m)
        np.testing.assert_allclose(dd,[21/26,-5/104,329/104],atol=2e-14)
        np.testing.assert_allclose(fields(y,dd,m)[1],[97/52,-1/4,1.],atol=2e-14)

    def test_potential_loophole_local_and_mixing_discriminant(self):
        for f,bracket in ((.3,.6256),(.9,-2.3696)):
            y,m=example(f,.6)
            dd=solve_jet(y,m)
            np.testing.assert_allclose(dd[:2],[.12,-.3712],atol=3e-14)
            np.testing.assert_allclose(fields(y,dd,m)[1],[.58,.26,1.],atol=3e-14)
            self.assertAlmostEqual(mixing_identity(y,dd,m)["bracket"],bracket,places=13)
            self.assertAlmostEqual(np.linalg.det(normal_system(y,m)[0]),-2*bracket)
            coarse=local_replay(y,m,steps=12)
            fine=local_replay(y,m,steps=48)
            self.assertGreater(min(fine["minimum_odd_coefficients"]),0.)
            self.assertLess(fine["max_residual"],coarse["max_residual"]/20)
            self.assertLess(fine["max_residual"],3e-11)

    def test_flat_collar_branch_and_ode_regularity(self):
        for s in (-1.,1.):
            y=[2.,3.,0.,s,0.,0.]
            m=lambda _: (.3,.25,0.,0.)
            dd=solve_jet(y,m)
            np.testing.assert_array_equal(dd,0.)
            np.testing.assert_array_equal(fields(y,dd,m)[0],0.)
            np.testing.assert_array_equal(fields(y,dd,m)[1],1.)
            M=normal_system(y,m)[0]
            self.assertAlmostEqual(np.linalg.det(M),-8/3)

    def test_mixing_identity_off_shell(self):
        rng=np.random.default_rng(821)
        def m(x):
            return .3+.18*x,.18,.6*np.exp(x),.6*np.exp(x)
        for _ in range(50):
            y=rng.uniform(-.7,.7,6)
            y[:2]+=1.5
            dd=rng.uniform(-1.,1.,3)
            F=mixing_identity(y,dd,m)
            c,t=fields(y,dd,m)[0][:2]
            self.assertAlmostEqual(F["lhs"]-F["rhs"],-(c+t)/(2*y[0]*y[1]),places=12)

    def test_independent_finite_difference_action(self):
        y=np.array([1.25,.91,.08,.22,-.061,.3])
        dd=np.array([.13,.072,-.14])
        def m(phi):
            return .3+.18*phi,.18,.6*np.exp(phi),.6*np.exp(phi)

        def d_fd(f,h):
            return (f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h)

        def grad(s,j):
            return d_fd(lambda x:reduced_action(s+x*np.eye(6)[j],m),.00045)

        def trajectory(x):
            return y+np.r_[x*y[3:]+(x*x/2)*dd,x*dd]

        euler=[grad(y,i)-d_fd(lambda x:grad(trajectory(x),i+3),.0005) for i in range(3)]
        energy=np.dot(y[3:],[grad(y,i) for i in range(3,6)])-reduced_action(y,m)
        C,T,A,S=fields(y,dd,m)[0]
        r,N=y[:2]
        np.testing.assert_allclose([energy,*euler],[2*N*C,-4*N*A,2*T,N*r*r*S],atol=3e-8)


if __name__=="__main__":
    unittest.main()
