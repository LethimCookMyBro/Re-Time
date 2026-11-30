import math
import unittest

from fgm_budget import tortoise
from fgm_precursor_gate import KAPPA, M, RP, echo, frozen_rn_seed, horizon, information_control, run, source


class PrecursorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = run()

    def test_common_precursor_and_shell_conservation(self):
        self.assertLess(self.results["source"]["junction_max_error"],1e-12)
        self.assertGreater(self.results["source"]["delta_m"],.01)
        for key in ("inside_station","outside_station"):
            first=self.results[key][0]
            self.assertAlmostEqual(first["excess_proper"],0.,places=10)
            self.assertAlmostEqual(first["slope"],1.)

    def test_inner_slope_and_solve_agree_while_pulse_crosses(self):
        rows=self.results["inside_station"]
        for x,y in zip(rows,rows[1:]):
            self.assertLessEqual(x["excess_proper"],y["excess_proper"])
            self.assertGreaterEqual(y["slope"],1.)
            self.assertLess(y["slope_finite_difference_error"],2e-8)
        self.assertGreater(rows[3]["slope"],1.)
        self.assertEqual(rows[-1]["slope"],1.)

    def test_outer_echo_gets_earlier_than_control_but_not_before_launch(self):
        rows=self.results["outside_station"]
        self.assertGreater(rows[4]["excess_proper"],.03)
        self.assertLess(rows[-1]["excess_proper"],-.02)
        self.assertLess(rows[-1]["slope"],1.)
        self.assertGreater(rows[-1]["elapsed_proper"],38.)
        self.assertGreater(rows[-1]["slope"],0.)
        self.assertLess(max(r["slope_finite_difference_error"] for r in rows),2e-8)

    def test_no_echo_changes_before_outward_signal_from_shell_command(self):
        a=self.results["outer_onset"]
        n=1600
        before=a["first_echo_launch_v_plus_at_support_boundary"]-.05
        actual,slope,_=echo(source(n),before,16/n,True)
        baseline=echo(source(n,0.),before,16/n,True)[0]
        self.assertAlmostEqual(actual,baseline,places=10)
        self.assertAlmostEqual(slope,1.,places=10)
        self.assertAlmostEqual(a["earliest_affected_receipt_tau_from_v_plus_zero"],19.79176864913)

    def test_echo_of_same_source_resolves_steps(self):
        n=1600
        d=source(n)
        row=self.results["outside_station"][-1]
        elapsed,slope,_=echo(d,row["launch_v"],16/n,True)
        self.assertAlmostEqual(elapsed,row["elapsed_proper"],places=8)
        self.assertAlmostEqual(slope,row["slope"],places=8)

    def test_exact_near_horizon_vs_weak_source_kernel(self):
        base=source(800,0)
        self.assertEqual(horizon(base),(0.,0.))
        data=self.results["conditional_exit"]
        self.assertAlmostEqual(data["weak_pulse_exact_over_linear"],1.,places=5)
        self.assertGreater(data["positive_pulse_threshold_over_frozen_seed"],1e18)
        tiny=source(1600,2*data["estimated_closure_luminosity_at_this_epoch"])
        threshold,_=horizon(tiny)
        self.assertAlmostEqual(threshold/data["fgm_frozen_optimal_seed_r_minus_rp_at_fixed_local_v0"],2.,places=4)

    def test_frozen_seed_uses_the_same_tortoise_normalization_as_fgm(self):
        rho=1e-7
        v=3.
        w=2*math.exp(KAPPA*(2*tortoise(M,RP-M,RP+rho)-v))
        self.assertAlmostEqual(frozen_rn_seed(w,v)/rho,1.,places=6)

    def test_hard_prefix_does_not_control_readout(self):
        broad,narrow=information_control(.1),information_control(1e-5)
        self.assertLess(narrow["hard_prefix_delta_ane"],10*broad["hard_prefix_delta_ane"])
        mid=information_control(.001)
        self.assertAlmostEqual(narrow["cylinder_excess_energy"]/mid["cylinder_excess_energy"],.1,places=6)
        self.assertLess(broad["straddling_cut_modular_energy"],0.)
        self.assertGreater(broad["straddling_cut_modular_energy"]+broad["straddling_cut_endpoint_term"],0.)
        self.assertGreater(broad["straddling_cut_tv_bound"],.015)
        self.assertLess(narrow["straddling_cut_tv_bound"],1.7e-5)
        self.assertLessEqual(narrow["all_records_tv_bound"],narrow["energy_only_tv_bound"])

    def test_fixed_tension_hold_is_outside_transient_near_equilibrium_window(self):
        screen=self.results["constant_tension_weak_field_screen"]
        self.assertLess(abs(screen["tension_force_fractional_mismatch"]),.003)
        self.assertGreater(screen["e_folds_during_dwell"],450.)
