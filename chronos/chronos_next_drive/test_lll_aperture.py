import math
import unittest

import numpy as np

from lll_aperture import (angular_overlap, cap, coaxial_overlap, lens, relative_code_budget,
                          remaining, return_shift, run, shape, taper)
from fermion_forcing import quadrature


class LllApertureTests(unittest.TestCase):
    def test_cap_trace_and_cubic_projection_with_direct_integration(self):
        q,a,core=9,.06,.75
        np.testing.assert_allclose(cap(q,0),0.)
        np.testing.assert_allclose(cap(q,1),1.)
        self.assertAlmostEqual(float(cap(q,a).sum()),q*a,places=13)
        lam,S2=taper(q,a,core)
        z,w=quadrature(24)
        for i,l in enumerate(lam):
            def integrand(x,t):
                return q*math.comb(q-1,i)*x**i*(1-x)**(q-1-i)*t
            x=a*core*(z+1)/2
            x1=a*core+a*(1-core)*(z+1)/2
            t=(1+z)/2
            integral=a*core/2*np.dot(w,integrand(x,1))+a*(1-core)/2*np.dot(w,integrand(x1,1-3*t*t+2*t**3))
            self.assertAlmostEqual(l,float(integral),places=12)
        self.assertGreater(S2,float(lam@lam))

    def test_cap_and_taper_at_research_reference_q(self):
        q,a=65536,math.sin(.15)**2
        base,sm=shape(q,a,1),shape(q,a,.75)
        self.assertAlmostEqual(base["trace_projected_squared"],1442.1934498222,places=8)
        self.assertAlmostEqual(base["poisson_north"],3.8158631166,places=9)
        self.assertAlmostEqual(base["poisson_south"],-.9889024752,places=9)
        self.assertLess(sm["discarded_fraction_of_angular_operator_strength"],.004)
        self.assertGreater(sm["peak_to_mean_common_flux"],base["peak_to_mean_common_flux"])

    def test_lens_and_hilbert_schmidt_bound_agree_with_spin_half(self):
        q,a=2,.06
        mask=shape(q,a,.75)
        lam,_=taper(q,a,.75)
        self.assertAlmostEqual(float(lens(a,a,0.)),a,places=14)
        self.assertEqual(float(lens(a,a,1.6)),0.)
        for angle in (.1,.3,.5,.8):
            c,s=math.cos(angle/2)**2,math.sin(angle/2)**2
            exact=c+2*lam[0]*lam[1]/float(lam@lam)*s
            lo,hi=angular_overlap(q,mask,angle)
            self.assertLessEqual(lo,exact)
            self.assertGreaterEqual(hi,exact)

    def test_coaxial_case_can_drown_signal_with_lossless_projection(self):
        self.assertAlmostEqual(coaxial_overlap(65536,.3,.3),1.,places=14)
        self.assertAlmostEqual(coaxial_overlap(65536,.3,.05),.1764517284,places=9)
        self.assertAlmostEqual(coaxial_overlap(65536,.3,.09),.3109462421,places=9)
        entire=math.sin(.15)**2*math.sqrt(65536/1442.1934498222)
        self.assertAlmostEqual(coaxial_overlap(65536,.3,math.pi),entire,places=12)
        self.assertLess(entire,.151)

    def test_no_retarded_angular_effect_after_the_pulse_and_shift_bound(self):
        T,s,start,E,radius=.5,1.2,.35,25.68,1.16e6
        self.assertEqual(remaining(T,T),0.)
        self.assertGreaterEqual(remaining(math.nextafter(T,0.),T),0.)
        bound=4*E/radius**2*remaining(start,T)
        d,proper=return_shift(-1,E,radius,s,start,T)
        self.assertGreater(d,-bound)
        self.assertLess(d,proper)
        self.assertLess(proper,0.)
        self.assertGreater(return_shift(3,E,radius,s,start,T)[1],0.)
        self.assertEqual(return_shift(-1,E,radius,s,.6,T),(0.,0.))
        with self.assertRaises(ValueError):
            return_shift(-1,E,radius,.03,start,T)

    def test_reference_route_and_refinement(self):
        d=run()
        r=d["aligned_theta_point30_route"]
        self.assertLess(r["from_bit_choice_to_collected_record_over_ell"],3.)
        self.assertGreater(r["from_bit_choice_to_collected_record_over_ell"],2.4)
        self.assertLess(r["universal_angular_only_advance_bound_after_collection_over_ell"],3e-11)
        self.assertLess(r["axis_refinement_128_to_256_over_ell"],2e-20)
        self.assertEqual(r["full_sphere_collection_angular_only_return_shift_over_ell"],0.)
        lo,hi=d["apertures"][5]["energy_tail_overlap_crossing_angle_rad"]
        self.assertTrue(.14<lo<hi<.15)

    def test_relative_flavor_code_energy_and_conservative_tail(self):
        b=relative_code_budget(25.6864,17.1121,294.4675)
        self.assertTrue(62 < b["conditional_total_energy_times_ell"] < 64)
        self.assertGreater(b["cantelli_upper_at_original_cut_cap"],.01)
        self.assertLess(b["cantelli_upper_at_twice_original_cut_cap"],.01)


if __name__=="__main__":
    unittest.main()

