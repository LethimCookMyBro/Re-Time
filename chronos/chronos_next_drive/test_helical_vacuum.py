import math
import unittest

import numpy as np

from helical_vacuum import (MINKOWSKI, antiperiodic_transverse_limit, casimir, echoes,
                           envelope, geometry, line_wightman, spectrum, variance, zero_mode)
from ori_ltb import quadrature


def pair_oracle(gap,sigma,twist):
    """Independent integral over a simplex above each mode pair threshold."""
    v=1-gap
    modes=[]
    for n in range(-20,21):
        q=2*math.pi*(n+twist)*sigma
        h=abs(q)/(gap if q>=0 else 2-gap)
        if h>=8:
            continue
        y,p=np.array([h,1.]),np.array([q+v*h,v])
        a,b,c=np.convolve(y,y),np.convolve(y,p),np.convolve(p,p)
        coef=np.stack((a,-math.sqrt(2)*b,c,(a-c)/math.sqrt(2)),axis=1)*sigma/(4*math.pi)
        modes.append((h,coef))
    x,w=quadrature(48)
    total=0.
    for h,a in modes:
        for k,b in modes:
            if h+k>=8:
                continue
            t=(8-h-k)*x
            weight=(8-h-k)*w*np.exp(-(t+h+k)**2)
            cross=a@b.T
            for i in range(3):
                for j in range(3):
                    total+=cross[i,j]*(weight@(t**(i+j+1)))*math.factorial(i)*math.factorial(j)/math.factorial(i+j+1)
    return total/2


class HelicalTest(unittest.TestCase):
    def test_clock_geometry_and_no_early_retarded_echo(self):
        v,ell=geometry(1.,.3)
        self.assertAlmostEqual(ell**2,1-v*v)
        for twist in (0.,.5):
            self.assertEqual(echoes(1.,.3,-.1,.6,twist),0.)
            self.assertEqual(echoes(1.,.3,.29,.6,twist),0.)
            self.assertEqual(echoes(1.,.3,.31,.6,twist),(-1 if twist else 1)*echoes(1.,.3,.31,.6,0.))
        with self.assertRaises(ValueError):
            echoes(1.,0.,.3,.6,0.)

    def test_lattice_moment_spectrum(self):
        gap,sigma=.18,.31
        y=np.array([.8,2.,4.,6.])
        for a in (0.,.5):
            q=2*math.pi*sigma*(np.arange(-20,21)+a)
            p=(1-gap)*y[:,None]+q
            ok=np.abs(p)<=y[:,None]
            f=(sigma/(4*math.pi))*np.stack(((y[:,None]**2*ok).sum(1),-(math.sqrt(2)*y[:,None]*p*ok).sum(1),
                                           (p*p*ok).sum(1),((y[:,None]**2-p*p)*ok).sum(1)/math.sqrt(2)),axis=1)
            np.testing.assert_allclose(spectrum(y,1.,gap,sigma,a),f,atol=1e-14,rtol=1e-14)

    def test_gaussian_noise_oracles(self):
        for a in (0.,.5):
            got=variance(1.,.37,.31,a,8,8.)
            self.assertAlmostEqual(got/pair_oracle(.37,.31,a),1.,places=10)
        self.assertAlmostEqual(variance(1.,.4,6.,0.)/zero_mode(1.,.4,6.),1.,places=11)
        ans=sum(n*variance(1.,0.,.25,a) for n,a in ((7,0.),(8,.5)))/(15*MINKOWSKI)
        self.assertAlmostEqual(ans,2.188571657338,places=10)
        self.assertLess(abs(variance(1.,.04,.02,.5)/MINKOWSKI-1),envelope(1.,.02)["relative_to_flat"])

    def test_tuned_massless_mean_and_common_mass_residual(self):
        m=.12
        for gap in (1.,.1,1e-5):
            x=casimir(1.,gap)
            self.assertEqual(x["rho_station"],0.)
            self.assertAlmostEqual(x["sectors"][1]/x["sectors"][0],-7/8,places=14)
            self.assertGreater(x["wick_sum"],0.)
        q=casimir(1.,1e-5,m)
        self.assertLess(abs(q["rho_station"]*16e-10/m**2-1),.002)
        a=casimir(1.,1e-6,m,48,48.)
        b=casimir(1.,1e-6,m,60,54.)
        self.assertAlmostEqual(a["rho_station"]/b["rho_station"],1.,places=7)

    def test_null_limit_singular_subleading_witnesses(self):
        eta=1e-3
        dw=(line_wightman(1.,0.,eta,0.)-1/(4*math.pi**2*eta**2))*eta
        da=(antiperiodic_transverse_limit(1.,eta)-1/(2*math.pi**2*eta**4))*eta**2
        self.assertAlmostEqual(dw,1/(8*math.pi),places=4)
        self.assertAlmostEqual(da,1/48,places=6)
        # Same eta limit in an actual spacelike quotient has no extra 1/eta pole.
        ordinary=(line_wightman(1.,.2,eta,0.)-1/(4*math.pi**2*eta**2))*eta
        self.assertLess(abs(ordinary/dw),.01)


if __name__=="__main__":
    unittest.main()
