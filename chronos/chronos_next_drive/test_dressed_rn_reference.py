import math
import json
import unittest
from pathlib import Path

import numpy as np

from dressed_rn_reference import defect, far_optics, interp, local_defect, quad, run, transit


class ReferenceTests(unittest.TestCase):
    def test_inversion_jacobian_and_trace(self):
        z=np.geomspace(.008,1,99); d=defect(z)
        np.testing.assert_allclose(d+defect(1/z)/z**2,0,atol=7e-14)
        def A(r): return 48/r**6-96/r**7+52/r**8
        r=1+z; R=1+1/z
        np.testing.assert_allclose(d[0]+d[1]+2*d[2],R**2*A(R)/z**2-r*r*A(r),atol=3e-14)
        np.testing.assert_allclose(local_defect(z,None),d*z,atol=5e-10)

    def test_integrals(self):
        nodes=np.linspace(0,1,200)
        d=quad(lambda z:defect(z)[0],0,1,nodes)
        l=quad(lambda z:z*(1+z)*(defect(z)[1]-defect(z)[0]),0,1,nodes)
        self.assertAlmostEqual(d,19/80+12*math.log(2)/5,places=10)
        self.assertAlmostEqual(l,-9+12*math.log(2),places=10)

    def test_new_metric_trace_and_conservation(self):
        z=np.linspace(.08,.97,22); r=1+z; s=np.log(z)
        for p in (1,3,4,8):
            u=z**p/(1+z**p); wp=u-1; wpp=p*u*(1-u)
            om=(1+z**p)**(1/p)/z; q=om*r
            a,c=1/r+wp,z/r+wp; cc=z/r**2
            k0=-(-cc+wpp+a*(a-c)); k1=-a*c; k2=-cc-wpp; k3=1-c*c
            ric=(k0+2*k1,k0+2*k2,k1+k2+k3)
            kr=(4*(k0*k0+2*k1*k1+2*k2*k2+k3*k3)-ric[0]**2-ric[1]**2-2*ric[2]**2)/q**4
            scal=-6*(p-1)*z**(p+2)/(r*r*(1+z**p)**(2+2/p))
            np.testing.assert_allclose((ric[0]+ric[1]+2*ric[2])/q**2,scal,atol=1e-14)
            H=p+2-2*z/r-(2*p+2)*u
            box=scal/q**2*(H**2-2*cc-(2*p+2)*wpp+(a+c)*H)
            base=48/r**6-96/r**7+52/r**8
            def J(s):
                z=np.exp(s)
                return local_defect(z,p)/(z*(1+z)**2)
            t,j,h=J(s)
            np.testing.assert_allclose((base+t+j+2*h)/om**4,kr+box,atol=3e-10)
            ds=.0007
            dj=(J(s-2*ds)[1]-8*J(s-ds)[1]+8*J(s+ds)[1]-J(s+2*ds)[1])/(12*ds)
            np.testing.assert_allclose(dj+a*(j-t)+2*c*(j-h)-4*wp*j,wp*base,atol=2e-7)

    def test_transit_radii_are_fixed_optically(self):
        # Coordinate-only radial reidentification from a Weyl shift: s and optical times unchanged.
        # In areal r, y=r-r*sigma; F_new=F(y)(1+r*sigma')^2, A_new=e^{2sigma}F(y).
        def sig(r):return .016/r**2+.009/r**4
        def ds(r):return -.032/r**3-.036/r**5
        def mu(r):
            f=(1-1/r)**2; f1=2*(1-1/r)/r**2
            return -r/2*(-r*sig(r)*f1+2*f*r*ds(r))
        def lapse_tail(r):return r*ds(r)-sig(r)
        for a,b in [(2.2,3.1),(3.,5.)]:
            self.assertAlmostEqual(transit(a,b,mu,lapse_tail,np.linspace(a,b,7)),0,places=11)

    def test_far_charge_and_clock_control(self):
        self.assertEqual(far_optics(2,-2,0),[-8,0,0])
        t=far_optics(3,2,3);self.assertEqual(t[:2],[-12,-15])
        self.assertAlmostEqual(t[2],-90-9/(5*math.pi))

    def test_measurement_domain(self):
        with self.assertRaises(ValueError):interp(np.array([[1,2],[2,3]]),.999)
        with self.assertRaises(ValueError):defect(0.)
        with self.assertRaises(ValueError):local_defect(.3,30)
        with self.assertRaises(ValueError):far_optics(0,1,1)
        with self.assertRaises(ValueError):transit(2.,3.,None,None,[])

    def test_source_reconstruction_and_pressure_discriminator(self):
        path=Path(__file__).resolve().parents[2]/'research-mission/dressed-rn-reference-verification'
        row=run(*(json.loads((path/n).read_bytes()) for n in ('figure-results.json','exterior-results.json')))
        self.assertLess(max(r['max_in_combined_half_strokes'] for r in row['mapped_stress_vs_outer_figure'].values()),.2)
        self.assertTrue(-.00232<row['folded']['mu_ADM']<-.00228)
        self.assertLess(max(r['abs_difference'] for r in row['transit']),1e-5)
        patch=row['exterior_minimal']
        self.assertTrue(all(v<0 for v in patch['total_mass_flare']))
        bridge=row['complete_conformal_bridges'][1];self.assertEqual(bridge['p'],4)
        self.assertGreater(bridge['quantum_half_opening_per_nGhbar_over_M2'],10*bridge['opening_stroke_scale'])
        self.assertGreater(bridge['stress_mixed_t_r_angular_at_throat'][1],10*bridge['throat_radial_stroke_scale'])
        self.assertLess(bridge['required_nGhbar_over_M2_from_throat_pressure'],0)


if __name__=='__main__': unittest.main()
