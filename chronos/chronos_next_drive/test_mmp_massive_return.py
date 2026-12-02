import math
import unittest

import numpy as np

from mmp_massive_return import (branch_gate, dipole_arc, energy, exponent,
                               line_lengths, packet, profile, scatter, stress)


class MassiveReturn(unittest.TestCase):
    def test_actual_dipole_and_lapse_matched_geometry(self):
        self.assertAlmostEqual(dipole_arc(2.,160.,12.),136.)
        full = 160*line_lengths([1.2],64)[0]
        self.assertAlmostEqual(dipole_arc(1.2,160.,0.),full,places=9)
        self.assertLess(dipole_arc(1.2,160.,12.),full-24)
        s,n,p = profile()
        self.assertTrue(np.all((n > 0) & (n <= 1)))
        self.assertTrue(np.allclose(s[:p],s[:p][::-1]))
        self.assertLess(s.sum(),sum(s/n))
        with self.assertRaises(ValueError):
            profile(rb=100.)

    def test_floquet_exact_limits_and_warp_bound(self):
        s = np.array([.7,1.1,2.2])
        n = np.array([.8,.2,1.])
        w = np.array([0.,.03,.4,1.])
        m = .4
        l = sum(s/n)
        ref = np.hypot(w*l,m*sum(s))
        got = exponent(w,s,n,m)
        self.assertAlmostEqual(got[0],ref[0])
        self.assertTrue(np.all(got[1:] > ref[1:]))
        self.assertTrue(np.allclose(ref,exponent(w,s,np.full(3,sum(s)/l),m)))
        self.assertAlmostEqual(energy(s,n,0.),-math.pi/(6*l))
        self.assertGreater(energy(s,n,m),energy(s,np.full(3,sum(s)/l),m))

    def test_variations_and_pointwise_sign(self):
        s,n,_ = profile(n=12)
        j = len(s)//2
        expect = -math.pi/(6*(sum(s/n)*n[j])**2)
        self.assertTrue(np.allclose(stress(s,n,0.,j),[expect,expect],rtol=1.e-6,atol=0.))
        v = stress(s,n,.04,j)
        self.assertTrue(np.all(v < 0))
        self.assertFalse(np.isclose(v[0],v[1],atol=0.))
        self.assertTrue(np.allclose(v,stress(s,n,.04,j,step=.001),rtol=2.e-6,atol=0.))
        a,b = 1.00001,1./1.00001
        self.assertAlmostEqual(energy(s,n*a,.04)/energy(s,n*b,.04),a/b,places=12)

    def test_open_frequency_barrier_and_massless_phase(self):
        s,n,p = profile(n=12)
        w = .35
        t,r = scatter(s[:p],n[:p],0.,w)
        self.assertAlmostEqual(t,np.exp(1j*w*sum(s[:p]/n[:p])))
        self.assertEqual(r,0.)
        h,m,w = 2.,.7,.4
        t,r = scatter(np.array([h]),np.ones(1),m,w,lead_mass=0.)
        k = math.sqrt(m*m-w*w)
        self.assertAlmostEqual(abs(t)**2,1/(1+(m*math.sinh(k*h)/k)**2))
        self.assertAlmostEqual(abs(t)**2+abs(r)**2,1.)

    def test_first_arrival_and_physical_gate(self):
        s,n,p = profile(n=12)
        for m in (0.,.08):
            data = packet(s,n,p,m,n=2304)
            self.assertEqual(data["max_before_b"],0.)
            self.assertEqual(data["max_before_a"],0.)
            self.assertAlmostEqual(data["norm_rel"],0.,places=10)
            self.assertGreater(data["peak_amp_b"],.6)
            self.assertGreater(data["peak_amp_a"],.4)
            self.assertGreaterEqual(data["peak_a"],data["length"])
        self.assertAlmostEqual(packet(s,n,p,0.,n=2304)["peak_a"],sum(s/n))
        q = branch_gate(256.,.35,g=1.,fraction=1.)
        self.assertLess(q["max_q_at_ell"],q["min_q_at_carrier"])


if __name__ == "__main__":
    unittest.main()
