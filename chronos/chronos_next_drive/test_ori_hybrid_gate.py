import unittest
from math import log1p, pi, sqrt

from ori_hybrid_gate import exit_U,outer_mass_floor,printed_handoff,pure_trace_bound,side_exit_peak


class OriHybridTests(unittest.TestCase):
    def test_printed_F_stage1_exact_formula(self):
        h=printed_handoff()
        self.assertAlmostEqual(h['F_at_2p7'],2.72846289737746,places=13)
        self.assertAlmostEqual(h['F_at_3p7'],3.52140012232811,places=13)
        self.assertAlmostEqual(h['Fprime_at_2p7'],.792937224950647,places=13)

    def test_axial_period_and_positive_radius_are_distinct(self):
        h=printed_handoff()
        self.assertAlmostEqual(h['physical_axial_radius'],20/(2*pi),places=14)
        self.assertAlmostEqual(h['ori_circumference_if_same_coefficient']/h['axial_circumference'],2*pi)
        self.assertLess(h['final_inner_orbit_signed_radius_strict_ceiling'],-5.1)
        self.assertGreater(printed_handoff(2*pi)['final_inner_orbit_signed_radius_strict_ceiling'],0)
        with self.assertRaises(ValueError): printed_handoff(0)

    def test_full_dust_gate_catches_pure_trace_taper(self):
        x=pure_trace_bound(20,4,18,38.1)
        self.assertLess(x['inverse_final_H_upper'],x['L0']+x['s3'])
        self.assertGreater(x['min_variable_compactness'],1)
        self.assertGreater(x['min_constant_compactness'],16/9)
        with self.assertRaises(ValueError): pure_trace_bound(4,1,5,11)
        with self.assertRaises(ValueError): pure_trace_bound(8,1,5,13)

    def test_asymptotic_mass_floor_scales_inverse_H(self):
        self.assertAlmostEqual(outer_mass_floor(.5),64/27)
        self.assertAlmostEqual(outer_mass_floor(.25)/outer_mass_floor(.5),2)
        with self.assertRaises(ValueError): outer_mass_floor(0)

    def test_misner_power_limit_closed_form(self):
        area,b=1.,.5601
        e=(sqrt(b*b+4*area)-b)**2/4
        y=side_exit_peak(area,b,0)
        self.assertAlmostEqual(y['epsilon_star'],e,places=14)
        ell=y['longitudinal_distance_at_star']
        self.assertAlmostEqual(ell,2*log1p(b/(2*sqrt(e))),places=13)
        shallow=1e-18
        expected=(2*shallow/(sqrt(b*b+4*shallow)+b))**2
        self.assertAlmostEqual(side_exit_peak(shallow,b,0)["epsilon_star"]/expected,1.,places=13)

    def test_sharp_optical_peak_and_strict_escape(self):
        y=side_exit_peak()
        e,l=y['epsilon_star'],y['longitudinal_distance_at_star']
        self.assertGreater(e,.57)
        self.assertAlmostEqual(exit_U(e,l),-1.,places=13)
        for offset in (.02,.15,.7):
            self.assertLess(exit_U(e,l+offset),-1.)
            if l>offset:
                self.assertLess(exit_U(e,l-offset),-1.)
        self.assertGreater(exit_U(.01,1),-.2)

    def test_deep_graph_does_not_protect_near_horizon(self):
        z=side_exit_peak(1/(4*(2.2e-12)**2))
        self.assertGreater(z['center_slice_to_N_failure_fraction'],.99999999999)
        with self.assertRaises(ValueError): side_exit_peak(.001,.5601,.02)


if __name__=="__main__":
    unittest.main()
