import math
import unittest

import numpy as np

from throat_source import BR, ESU, P, bridge_jets, components, complement, invariants, local, parametrix


class ThroatSourceTest(unittest.TestCase):
    def test_analytic_BR_and_ESU(self):
        # Identical optical spectrum; nG factors not part of this matter test.
        q=1/(2880*math.pi**2)
        self.assertAlmostEqual(invariants(BR)[2],4*q,places=15)
        np.testing.assert_array_equal(local(BR),[0.,0.])
        self.assertEqual(components(local(BR),4*q)["rho"],-q)
        z=components(local(ESU),invariants(ESU)[2])
        self.assertAlmostEqual(z['rho'],1/(480*math.pi**2),places=15)
        self.assertAlmostEqual(z['pr'],z['rho']/3,places=15)
        self.assertEqual(z['trace'],0.)

    def test_minkowski_temporal_pole(self):
        # Canonical flat 3-momentum Green function 1/(2k) with two null derivatives.
        # Angular integration gives (1-1/3) k^2 on the Euclidean time split.
        z,w=np.polynomial.laguerre.laggauss(8)
        for s in [.08,.4]:
            pole=(w@z**3)/(3*math.pi**2*s**4)
            self.assertAlmostEqual(pole*s**4,16/(8*math.pi**2),places=13)

    def test_scale_conversion(self):
        j=bridge_jets(4)
        self.assertEqual(bridge_jets(1),(0.,.5,0.,-.5))
        B=parametrix(j)[:,0]
        np.testing.assert_allclose(local(j,math.sqrt(2))-local(j),B*math.log(2)/(8*math.pi**2),
                                   rtol=1e-12,atol=1e-16)
        with self.assertRaises(ValueError):
            local(j,0.)

    def test_uv_rectangle_complement_exact_controls(self):
        p=P([1.]); f=complement([[p,p]],28,0.)[0]
        self.assertAlmostEqual(f[0],4/3*7*1.2020569031595942854/(4*math.pi**2),places=13)
        self.assertAlmostEqual(f[1],16/15*31*1.036927755143369926/(4*math.pi**2),places=13)
        g=complement([[p,p]],28,16.)[0]
        self.assertTrue(np.all((g>0)&(g<f)))


if __name__=='__main__':unittest.main()
