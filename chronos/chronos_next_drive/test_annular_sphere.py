import math
import unittest

import numpy as np

from annular_sphere import charge_integrals, expansion_bound, incoming_lower, measure, reference, round_trace_screen, sphere
from ori_ltb import quadrature


class SphereTest(unittest.TestCase):
    def test_flat_and_schwarzschild_charge_normalization(self):
        a=8.
        u,w=quadrature(12)
        t=np.arccos(2*u-1)[:,None]
        p=(2*math.pi*np.arange(16)/16)[None,:]
        weight=np.broadcast_to((4*math.pi/16)*w[:,None],(12,16))
        v=sphere(a,0.,reference(a),t,p)
        self.assertAlmostEqual(float(v["theta_out"][0,0]),2/a)
        self.assertAlmostEqual(float(v["theta_in"][0,0]),-2/a)
        for M in (0.,.125):
            f=1-2*M/a
            v.update(theta_out=np.full_like(weight,2*math.sqrt(f)/a),
                     theta_in=np.full_like(weight,-2*math.sqrt(f)/a),
                     gauss_combo=np.full_like(weight,2*M/a**3))
            C=charge_integrals(v,weight,np.zeros((12,16,2,2)))
            self.assertAlmostEqual(C["E"],2*math.sqrt(4*math.pi)*M,places=12)
            np.testing.assert_allclose([C[k] for k in ("P","G","L")],0.,atol=1e-13,rtol=0.)

    def test_electric_dipole_and_integration_by_parts(self):
        u,w=quadrature(12)
        t=np.arccos(2*u-1)[:,None]
        p=(2*math.pi*np.arange(16)/16)[None,:]
        weight=np.broadcast_to((4*math.pi/16)*w[:,None],(12,16))
        v=sphere(8.,0.,0.,t,p)
        # On the unit sphere choose B=dY_z with eta=0. div B=-2Y_z.
        v["phi"][:]=1.
        v["qinv"][:]=np.eye(2)
        v["gauss_combo"][:]=0.
        d=np.zeros((12,16,2,2))
        d[...,0]=2*math.sqrt(3/(4*math.pi))*v["round_tangent"][...,2,:]
        C=charge_integrals(v,weight,d)
        np.testing.assert_allclose(C["P"],[0.,0.,2.],atol=1e-13,rtol=0.)
        np.testing.assert_allclose(C["G"],[0.,0.,-math.sqrt(2)],atol=1e-13,rtol=0.)
        np.testing.assert_allclose(C["L"],0.,atol=1e-13,rtol=0.)

    def test_exact_vacuum_sphere_gb_and_collar(self):
        p0=reference(8.)
        b=expansion_bound((7.75,8.25),.03,p0)
        self.assertGreater(b["margin"],.016)
        self.assertGreater(incoming_lower(8.25,.03,p0),.50)
        self.assertLess(expansion_bound((7.,9.),.03,p0)["margin"],0.)
        for a in (7.75,8.,8.25):
            r=measure(a,.03,p0,14,16)
            self.assertAlmostEqual(r["gauss_bonnet"],4*math.pi,places=8)
            self.assertGreater(r["theta_out"][0],b["theta_out_lower"])
            self.assertLess(r["theta_in"][1],b["theta_in_upper"])
            np.testing.assert_allclose([r["charges"][k] for k in ("P","L","G")],0.,atol=2e-8,rtol=0.)
        v=sphere(8.,.03,p0,np.arccos(np.linspace(-.124,.124,64))[:,None],np.linspace(0,2*math.pi,20)[None,:])
        for key in ("alpha_out","alpha_in"):
            np.testing.assert_allclose(np.sum(v["qinv"]*v[key],axis=(-2,-1)),0.,atol=2e-13,rtol=0)
        np.testing.assert_allclose(v["rho"]+v["sectional_tangent"],0.,atol=2e-13,rtol=0)

    def test_rejects_nonvacuum_and_missing_spacelike_support(self):
        with self.assertRaises(ValueError):
            measure(2.82,.03,0.,8,8)
        with self.assertRaises(ValueError):
            measure(10.,.03,0.,8,8)
        with self.assertRaises(ValueError):
            expansion_bound((8.,7.),.03,0.)

    def test_round_spectral_witness(self):
        u,w=quadrature(35)
        mu=2*u-1
        Y20=math.sqrt(5/(4*math.pi))*(3*mu**2-1)/2
        ans=round_trace_screen(Y20[:,None],(4*math.pi*w)[:,None],mu,20)
        self.assertAlmostEqual(ans["lower_bound"],6**3/2**1.5,places=10)
        self.assertEqual(ans["strongest_l"],2)
        self.assertAlmostEqual(ans["trace_L2"],1.,places=12)


if __name__=="__main__":
    unittest.main()
