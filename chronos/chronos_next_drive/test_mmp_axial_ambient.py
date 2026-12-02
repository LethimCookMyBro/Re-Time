import math
import unittest

import numpy as np

from mmp_axial_ambient import ambient, closed_root, dipole, dtn, form_test, mouth
from mmp_static_gate import line_lengths


class AxialAmbient(unittest.TestCase):
    def test_canonical_mouth_and_exact_threshold_including_delta(self):
        for r in (1.001,1.4,3.2,100):
            for l,q,S in ((2,3,.5),(3,500,1.e4),(4,2**19,1.e31)):
                V,u,d1,d2,N=mouth(r,l,q,S)
                scale=max(abs(V).max()*abs(u).max(),1.e-30)
                self.assertLess(np.max(abs(V-V.T)),1.e-14*max(abs(V).max(),1.))
                self.assertTrue(np.all(np.triu(V,1)<=0.))
                self.assertLess(np.max(abs(V@u-d2)),scale*1.e-14)
                self.assertTrue(np.all(u>0))
                self.assertGreater(-u@d1,0.)
        self.assertLess(np.linalg.eigvalsh(mouth(1.4,2,1000,50.)[0])[0],0.)

    def test_ground_state_form_requires_the_boundary(self):
        raw,pos,edge=form_test(1.1,6.,3,177,70.)
        self.assertGreater(pos,0.)
        self.assertGreater(edge,0.)
        self.assertAlmostEqual(raw/(pos+edge),1.,places=12)
        self.assertGreater(abs(raw-pos)/raw,.001)

    def test_retarded_dtn_passivity_and_dc_parity(self):
        L=2.8
        np.testing.assert_allclose(dtn(0,L)@np.ones(2),0.,atol=0.)
        np.testing.assert_allclose(dtn(0,L)@np.array([1.,-1.]),np.array([2.,-2.])/L)
        s=.031+.74j
        e=np.linalg.eigvals(dtn(s,L)/s)
        self.assertTrue(np.all(e.real>0))
        lhs=dtn(s,L)[0,1]
        rhs=-2*s*sum(np.exp(-(2*n+1)*s*L) for n in range(370))
        self.assertAlmostEqual(lhs,rhs)
        tiny=1.e-5
        self.assertAlmostEqual(np.sum(dtn(tiny,L))/tiny**2,L,places=5)

    def test_true_dipole_and_static_energy(self):
        nu=np.array([.03,.2,1.,1.8])
        L,J=dipole(nu,80)
        np.testing.assert_allclose(L,line_lengths(nu,100),rtol=2.e-9)
        self.assertTrue(np.all(dipole(nu,80,rb=.02)[0]<L))
        self.assertTrue(np.all(J>0))
        power,*_=ambient(2,1.e-5,.005)
        power20,*_=ambient(2,1.e-5,.02)
        self.assertTrue(.5<power20<power<.6)

    def test_growth_requires_negative_signed_static_weight(self):
        L=np.array([1.,7.])
        w=np.array([.3,.7])
        W=-1.e-9
        root=closed_root(L,w,20.,W)
        self.assertAlmostEqual(root/math.sqrt(-W/(20.+w@L)),1.,places=10)
        self.assertLess(root,math.sqrt(-W/20.))
        self.assertIsNone(closed_root(L,w,20.,-W))
        self.assertIsNone(closed_root(L,w,20.,0.))


if __name__=="__main__":
    unittest.main()
