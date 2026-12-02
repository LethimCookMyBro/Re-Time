import math
import unittest

import numpy as np

from magnetic_return import geometry, links, passive_length_floor, prepare, primitive


class MagneticReturnTest(unittest.TestCase):
    def test_conformal_length_and_radial_distance(self):
        x=.77;th=1.1
        def point(x,s):
            A=1/(2*(math.cosh(x)-math.cos(s)))
            return np.array([A*math.sin(s),A*math.sinh(x)])
        h,R=geometry(x,th);eps=1e-5
        J=np.stack([(point(x+eps,th)-point(x-eps,th))/(2*eps),
                    (point(x,th+eps)-point(x,th-eps))/(2*eps)])
        np.testing.assert_allclose(J@J.T,h*h*np.eye(2),atol=2e-10)
        self.assertAlmostEqual(R,np.linalg.norm(point(x,th)),places=14)
        for b in (2.,4.,6.):
            self.assertAlmostEqual(2*point(b,math.pi)[1],math.tanh(b/2),places=14)

    def test_exponential_fit_exact_zero(self):
        q=16;m=3.5
        theta=np.linspace(.01,math.pi-.02,92);h=np.diff(theta)
        for x in (0.,.5,3.):
            f=primitive(x,theta,q,m);f=np.exp(f-f.max())
            a,c=links(x,theta,h,q,m)
            np.testing.assert_allclose(a*f[:-1]+c*f[1:],0,atol=2e-13)
            a=.5/np.hypot(np.sinh(x/2),np.sin(theta/2))
            # Integral derivative equals (m−A_phi)/sin(theta) in the shared patch.
            Ap=q*a*np.cosh(x/2)*(1-np.cos(theta))
            fd=(primitive(x,theta+1e-7,q,m)-primitive(x,theta-1e-7,q,m))/2e-7
            np.testing.assert_allclose(fd,(m-Ap)/np.sin(theta),rtol=5e-7,atol=3e-7)

    def test_open_model_validation_and_symmetry(self):
        p=prepare(16,8.5,n=24,nx=48,b=3.,r_cap=5.,far=5)
        self.assertGreater(p['g'].min(),0.)
        np.testing.assert_allclose(np.linalg.norm(p['z']),1.,atol=1e-15)
        np.testing.assert_allclose(p['hfield'],p['hfield'][::-1],rtol=3e-14)
        np.testing.assert_allclose(p['cap'],p['cap'][::-1],rtol=3e-13)
        for args in ((16,0.),(1,1.5),(16,1.)):
            with self.assertRaises(ValueError):prepare(*args)
        with self.assertRaises(ValueError):prepare(12,1.5,nx=25)

    def test_passive_length_floor(self):
        self.assertAlmostEqual(passive_length_floor(0),1.,places=15)
        prior=1.
        for d in (0.01,0.1,1.,10.,1000.):
            y=passive_length_floor(d)
            self.assertGreater(y,prior)
            self.assertAlmostEqual((4*y**3/(y+1)**2-y)/(3*d),1.,places=13)
            prior=y
        with self.assertRaises(ValueError):passive_length_floor(-.1)


if __name__=='__main__':unittest.main()
