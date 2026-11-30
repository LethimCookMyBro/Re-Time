import math
import unittest

import numpy as np

from lll_window import (causal_profile, clock, cut, cut_energy_certificate, finite_separation,
                        integrals, meter, run, spectrum)


class LllWindowTests(unittest.TestCase):
    def test_detector_cylinder_tail_and_independent_numbers(self):
        P,T=math.pi+.15,.5
        for d,ref in ((.125,731.242897),(.5,12.804291),(.75,11.304588),(1.,7.601116)):
            small=meter(T,P,d,modes=8192)
            big=meter(T,P,d,modes=32768)
            self.assertLess(small["energy_times_T_optimistic_cutoff"],big["energy_times_T_sufficient"])
            self.assertLess(big["energy_times_T_sufficient"],small["energy_times_T_sufficient"])
            self.assertAlmostEqual(big["energy_times_T_optimistic_cutoff"],ref,delta=5e-6)
        self.assertGreater(meter(T,P,.5)["energy_times_T_sufficient"],meter(T,P,1.)["energy_times_T_sufficient"])

    def test_uniform_period_envelope_can_cover_an_ideal_long_loop(self):
        P=math.pi+.15
        guarded=meter(.5,P,.5,period_floor=P)
        lower=max(meter(.5,Q,.5)["energy_times_T_optimistic_cutoff"] for Q in (P,3.8,8.,20.))
        self.assertGreater(guarded["energy_times_T_sufficient"],lower)
        self.assertGreater(guarded["period_mismatch_covariance_upper"],0.)

    def test_no_future_image_in_retarded_switching(self):
        P,D=math.pi+.15,2.4
        self.assertEqual(causal_profile(D-P+.1,D,P,.5),0.)
        self.assertEqual(causal_profile(D-1e-5,D,P,.5),0.)
        value=causal_profile(D+.1,D,P,.5)
        self.assertGreater(value,0.)
        self.assertAlmostEqual(causal_profile(D+P+.1,D,P,.5),value,places=13)

    def test_retarded_pulse_satisfies_all_jt_constraints(self):
        def shift(u,v):
            A,B,_=integrals(u,.5)
            return math.tan((v-u)/2)*A-B
        u,v,h=.317,.913,3e-5
        s=(v-u)/2
        f=shift(u,v)
        fu=(shift(u+h,v)-shift(u-h,v))/(2*h)
        fv=(shift(u,v+h)-shift(u,v-h))/(2*h)
        fuu=(shift(u+h,v)-2*f+shift(u-h,v))/h**2
        fvv=(shift(u,v+h)-2*f+shift(u,v-h))/h**2
        fuv=(shift(u+h,v+h)-shift(u+h,v-h)-shift(u-h,v+h)+shift(u-h,v-h))/(4*h*h)
        self.assertAlmostEqual(fuu+math.tan(s)*fu,-(1-math.cos(4*math.pi*u/.5))/.5,delta=8e-7)
        self.assertAlmostEqual(fvv-math.tan(s)*fv,0.,delta=1e-7)
        self.assertAlmostEqual(fuv+f/(2*math.cos(s)**2),0.,delta=1e-7)
        self.assertEqual(shift(-.2,v),0.)

    def test_fixed_area_cuts_and_exact_matched_transit_sign(self):
        s,b=1.2,.03
        self.assertAlmostEqual(cut_energy_certificate(s,.1),.056731525412,places=12)
        self.assertEqual(cut(0.,.5,b,s,1)[0],s)
        r,_=cut(.375,.5,b,s,1)
        l,_=cut(.375,.5,b,s,-1)
        self.assertAlmostEqual(r-l,2.40106772302,places=10)
        for u in np.linspace(0,math.pi,27):
            r,cr=cut(float(u),.5,b,s,1)
            l,cl=cut(float(u),.5,b,s,-1)
            self.assertGreaterEqual(r-l,2*s-1e-14)
            self.assertGreater(min(cr,cl),0.)
        self.assertAlmostEqual(clock(.4,.5,0.,s,1),.4/math.cos(s),places=13)
        with self.assertRaises(ValueError):
            cut(.1,.5,.1,s,1)

    def test_spectral_tail_and_collected_record(self):
        spec=spectrum(.5,math.pi+.15,25.6,4096)
        self.assertLessEqual(abs(spec["resolved_energy"]-25.6),spec["spectral_energy_tail_upper"])
        self.assertLess(spec["energy_fraction_above_center_gap_upper"],.001)
        self.assertGreater(spec["energy_sd_upper"],16.)
        results=run()
        r=results["fixed_cut_mean_JT_example_q65536"]
        self.assertGreater(r["from_bit_choice_to_collected_record_global_over_ell"],4.8)
        self.assertLess(r["collected_record_u_over_ell"],math.pi)
        self.assertLess(results["charge_sweep"][-1]["energy_cantelli_upper_above_mean_JT_cut_certificate"],.01)

    def test_nonzero_separation_rejects_marginal_short_throat_budget(self):
        np.testing.assert_allclose(finite_separation(0.),(1/16,1/16),rtol=1e-13)
        self.assertAlmostEqual(finite_separation(.15)[0],.03960071546476,places=12)
        d=run()
        row=d["charge_sweep"][1]
        cap=d["sufficient_timelike_cut_load"]
        self.assertLess(row["short_separation_mean_load_E_ell_over_C0"],cap)
        self.assertGreater(row["mean_load_E_ell_over_C0"],cap)


if __name__=="__main__":
    unittest.main()

