import math
import unittest

import numpy as np

from compensated_shell_loop import actuator, construction, evaluate, screen, throat_curvature


class CompensatedShellLoop(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.coarse=evaluate()
        cls.fine=evaluate(dt=.25)

    def test_common_clock_with_actual_neck_matching(self):
        x=self.fine
        self.assertGreater(x["base_loop"],90.)
        self.assertAlmostEqual(x["pre_drive_control"],x["base_loop"],places=9)
        self.assertLess(x["returned_same_clock"],x["emitted"])
        self.assertAlmostEqual(x["final_loop"],x["base_loop"]+x["phase_after"],places=6)
        self.assertGreater(x["reflector_control"],80.)
        self.assertAlmostEqual(x["reverse_min"],x["base_loop"],places=9)
        self.assertIsNone(evaluate(600.)["radial_null_equal"])

    def test_interval_and_shortcut_ties_are_distinct(self):
        x=self.fine
        a,b=x["radial_direct_tie"],x["radial_null_equal"]
        self.assertTrue(a["in_constant_hold"] and b["in_constant_hold"])
        self.assertLess(a["emission_time"],b["emission_time"])
        gap=construction(.15)[2]
        self.assertAlmostEqual((b["emission_time"]-a["emission_time"])*(1-x["hold_slope"]),2*gap,places=6)
        self.assertAlmostEqual(b["return_map_slope"],x["hold_slope"],places=8)
        self.assertGreater(x["hold_frequency_gain"],1.)
        self.assertEqual(x["windings_for_1000x_eikonal_gain"],702)

    def test_actuator_junction_density_and_pressure(self):
        r,v,a,m=15.,-.12,.003,.15
        bm,bp,_,_,sig,ps=actuator(r,v,a,m)
        original=(bm-bp)/(4*math.pi*r)
        p=((a+(1+m)/r**2)/bp-(a+1/r**2)/bm+(bp-bm)/r)/(8*math.pi)
        self.assertAlmostEqual(sig,original)
        self.assertAlmostEqual(ps,p/original)
        self.assertLess(self.fine["max_abs_pressure_over_density"],.1)
        self.assertLess(self.fine["throat_proper_mass"],0.)
        self.assertLess(self.fine["shield_proper_mass_each"],0.)
        with self.assertRaises(ValueError):
            actuator(2.05,0.,0.,.15)

    def test_affine_shell_sum_and_optical_expansion_agree(self):
        for r,v in ((30.,0.),(12.,0.),(18.,-.19),(18.,.19)):
            w=screen(.15,r,v,.005)
            self.assertAlmostEqual(w["affine_ANEC_times_G"],w["raychaudhuri_times_G"])
            self.assertLess(w["affine_ANEC_times_G"],-w["incoming_lower_cost"])
            self.assertTrue(all(np.sign(a)==b for a,b in zip(w["contributions_times_G"],(-1,1,-1,1,-1))))
        self.assertAlmostEqual(self.fine["hold_radial_stress"]["E_out_over_in"],self.fine["hold_frequency_gain"])

    def test_local_throat_stability_and_independent_material_potential(self):
        for a in (2.01,2.5,2.9,3.,5.,50.):
            for eta in (0.,.25,1.):
                self.assertLess(throat_curvature(a,eta),0.)
        a,eta,h=5.,.4,.001
        f=math.sqrt(1-2/a)
        sig0=-f/(2*math.pi*a)
        p0=(1-1/a)/(4*math.pi*a*f)
        c=(p0-eta*sig0)/(1+eta)
        def V(r):
            sig=-c+(sig0+c)*(a/r)**(2*(1+eta))
            return 1-2/r-(2*math.pi*r*sig)**2
        self.assertAlmostEqual((V(a+h)+V(a-h)-2*V(a))/h**2,throat_curvature(a,eta),places=7)

    def test_refinement_and_optical_lower_envelope(self):
        x,y=self.coarse,self.fine
        self.assertLess(abs(x["final_loop"]-y["final_loop"]),1.e-6)
        self.assertLess(abs(x["radial_null_equal"]["emission_time"]-y["radial_null_equal"]["emission_time"]),1.e-5)
        self.assertGreater(y["min_local_optical_correction"],-1.e-12)
        self.assertLess(y["decomposition_error"],1.e-6)
        self.assertGreater(x["conservation_relative"]/y["conservation_relative"],3.9)


if __name__=="__main__":
    unittest.main()
