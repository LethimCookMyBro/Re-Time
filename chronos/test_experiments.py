import csv
import json
import math
import tempfile
import unittest
from pathlib import Path

import experiments as e


class KinematicsTests(unittest.TestCase):
    def test_ideal_13(self):
        p = e.profile(225, math.inf, e.proper_velocity(0.8))
        self.assertAlmostEqual(p["proper_time_s"], 135)
        self.assertAlmostEqual(p["lag_s"], 90)
        self.assertAlmostEqual(p["turnaround_excursion_ls"], 90)
        r = e.route(p["lag_s"], 60, 0.8, 2)
        self.assertEqual(r["external_s"], 75)
        self.assertAlmostEqual(r["budget_s"], 13)
        self.assertAlmostEqual(r["post_trip_departure_offset_min_s"], 13)

    def test_finite_acceleration_penalty(self):
        w, a = e.proper_velocity(0.8), 3e7
        p = e.profile(225, a, w)
        pen = 4 * e.C / a * (math.asinh(w) - 0.8)
        self.assertAlmostEqual(90 - p["lag_s"], pen, places=12)
        self.assertAlmostEqual(e.route(p["lag_s"], 60, 0.8, 2)["budget_s"], 1.06377173216)
        self.assertLess(p["turnaround_excursion_ls"], 90)
        self.assertAlmostEqual(4 * p["ramp_s"] + p["coast_s"], 225)

    def test_small_and_zero_acceleration(self):
        a, T = 9.80665, 225
        w = a * T / (4 * e.C)
        p = e.profile(T, a)
        self.assertEqual(p["coast_s"], 0)
        self.assertAlmostEqual(p["lag_s"] / (T * w ** 2 / 6), 1, places=10)
        self.assertEqual(e.profile(T, 0)["lag_s"], 0)
        self.assertEqual(e.profile(T, 3e7, 0)["lag_s"], 0)

    def test_null_and_timelike_predicates_are_distinct(self):
        cases = [(61, "late", "no_causal_return"), (62, "late", "null_limit"),
                 (63, "late", "timelike_return_exists"), (77, "zero", "timelike_return_exists"),
                 (90, "retro_arrival", "timelike_return_exists")]
        for lag, selected, exterior in cases:
            with self.subTest(lag=lag):
                r = e.route(lag, 60, 0.8, 2)
                self.assertEqual(r["selected_route"], selected)
                self.assertEqual(r["exterior_limit"], exterior)

    def test_peak_and_accel_optimization(self):
        w = e.proper_velocity(0.8)
        amin = e.min_accel_for_lag(225, 90)
        self.assertAlmostEqual(e.profile(225, amin)["lag_s"], 90, places=10)
        self.assertLess(e.profile(225, amin * 0.999)["lag_s"], 90)
        self.assertIsNone(e.min_accel_for_lag(225, 90, w))
        at_fixed_peak = e.min_accel_for_lag(225, 77, w)
        self.assertGreater(at_fixed_peak, amin)
        self.assertAlmostEqual(e.profile(225, at_fixed_peak, w)["lag_s"], 77, places=10)
        self.assertLess(e.profile(225, at_fixed_peak * 0.999, w)["lag_s"], 77)
        state = e.min_peak_for_lag(225, 3e7, 90)
        self.assertAlmostEqual(state["actual_peak_beta"], 0.849075985565)
        self.assertAlmostEqual(state["lag_s"], 90, places=10)
        self.assertLess(e.profile(225, 3e7, 0.999 * state["peak_w"])["lag_s"], 90)
        self.assertIsNone(e.min_peak_for_lag(225, 1e7, 90))
        self.assertIsNone(e.min_peak_for_lag(225, math.inf, 225))

    def test_invalid_inputs(self):
        for value in (-0.1, 1.0, math.nan, math.inf):
            with self.subTest(value=value), self.assertRaises(ValueError):
                e.proper_velocity(value)
        for function, args in (
            (e.profile, (0, 1)), (e.profile, (1, -1)), (e.profile, (1, math.inf)),
            (e.profile, (1, 1, math.nan)),
            (e.route, (12, 1, 1, 2)), (e.route, (12, 0, 0.9, 2)),
            (e.route, (12, 1, 0.9, -2)), (e.min_accel_for_lag, (1, -1)),
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                function(*args)


class ShellTests(unittest.TestCase):
    def test_radial_and_tangential_nec(self):
        near = e.shell(0.4, 0.5)
        self.assertGreater(near["a_sigma_plus_p"], 0)
        self.assertTrue(near["tangential_nec_pass"])
        self.assertLess(near["a_radial_nec_weight"], 0)
        for key in ("radial_nec_pass", "full_nec_pass", "wec_pass", "sec_pass", "dec_pass"):
            self.assertFalse(near[key])
        self.assertEqual(e.shell(1 / 3, 0.5)["a_sigma_plus_p"], 0)
        self.assertLess(e.shell(0.2, 0.5)["a_sigma_plus_p"], 0)

    def test_stability_domain_and_counterexample(self):
        for i in range(501):
            x = 0.4999 * i / 500
            for eta in (0, 0.5, 1.0):
                self.assertLess(e.shell(x, eta)["a2_vpp"], 0)
        state = e.shell(0.4, 4.0)
        self.assertAlmostEqual(state["a2_vpp"], 0.4)
        self.assertTrue(state["linear_radial_stability_pass"])
        self.assertFalse(state["closure_screen_pass"])
        self.assertFalse(state["full_nec_pass"])
        for x in (-0.1, 0.5, math.nan):
            with self.assertRaises(ValueError):
                e.shell(x, 0.5)

    def test_independent_conservation_potential(self):
        h = 0.001
        for x, eta in ((0.1, 0.2), (0.4, 4.0), (0.2, -1.0), (1 / 3, 0)):
            with self.subTest(x=x, eta=eta):
                vm, v0, vp = (e.shell_potential(i, x, eta) for i in (1 - h, 1, 1 + h))
                self.assertAlmostEqual(v0, 0, places=14)
                self.assertLess(abs((vp - vm) / (2 * h)), 2e-5)
                self.assertLess(abs((vp - 2 * v0 + vm) / h ** 2 - e.shell(x, eta)["a2_vpp"]), 1e-5)

    def test_optical_time_cost_threshold_and_convergence(self):
        R, budget = 6, 15
        self.assertIsNone(e.minimize_shell_mass(0, R, 1))
        self.assertIsNone(e.minimize_shell_mass(-1, R, 0.8))
        optimum = e.minimize_shell_mass(budget, R, 1)
        selected = e.minimize_shell_mass(budget, R, 0.8)
        z = optimum["log_relative_horizon_gap"]
        self.assertAlmostEqual(optimum["selected_time_over_m"], budget, places=13)
        self.assertGreater(selected["abs_shell_mass_over_m"], optimum["abs_shell_mass_over_m"])
        self.assertGreater(e.optical_latency(z - 1e-4, R), budget)
        self.assertLess(e.optical_state(z - 1e-4, R, 1)["abs_shell_mass_over_m"],
                        optimum["abs_shell_mass_over_m"])
        self.assertAlmostEqual(optimum["m_times_radial_anec_over_killing_energy"],
                               -1 / (2 * math.pi * optimum["a_over_m"]))
        self.assertGreater(e.optical_state(-10, R, 1)["m_times_p"], optimum["m_times_p"])
        errors = [r["abs_error_over_m"] for r in e.optical_validation(optimum["a_over_m"], R)]
        self.assertLess(errors[-1], 1e-5)
        self.assertGreater(errors[-2] / errors[-1], 3.9)


class SamplingTests(unittest.TestCase):
    def test_lhs_exact_stratification_and_reproducibility(self):
        bounds = {"a": (1, 3), "b": (5, 5.5)}
        count = 8
        rows = list(e.lhs(bounds, count, 431))
        self.assertEqual(rows, list(e.lhs(bounds, count, 431)))
        self.assertNotEqual(rows, list(e.lhs(bounds, count, 432)))
        for key, (a, b) in bounds.items():
            self.assertEqual(sorted(int((r[key] - a) * count / (b - a)) for r in rows), list(range(count)))

    def test_pareto_and_ties(self):
        points = [(1, 1), (2, 1), (2, 2), (3, 3), (3, 3), (0, 3)]
        rows = [{"id": i, "benefit": h, "cost": c} for i, (h, c) in enumerate(points)]
        obtained = e.pareto(rows, ("benefit", "cost"), (1, -1))
        self.assertEqual({r["id"] for r in obtained}, {1, 3, 4})
        self.assertEqual(e.spearman([1, 2, 3], [3, 2, 1]), -1)
        self.assertIsNone(e.spearman([1, 1, 1], [3, 2, 1]))

    def test_validation_convergence_and_falsification(self):
        results = e.validation()
        families = (
            ("quadrature", "absolute_error_s", 3e-7),
            ("finite_difference_vpp", "max_abs_error", 2e-6),
            ("dynamic_conservation", "max_abs_residual", 5e-9),
        )
        for family, f, tolerance in families:
            with self.subTest(family=family):
                errs = [r[f] for r in results[family]]
                self.assertLess(errs[-1], tolerance)
                for big, small in zip(errs, errs[1:]):
                    self.assertGreater(big / small, 3.8)
                    self.assertLess(big / small, 4.2)
        self.assertEqual(results["smooth_profile_falsification"]["violations"], 0)

    def test_artifact_schema_and_reproducibility(self):
        with tempfile.TemporaryDirectory() as temp:
            out1, out2 = Path(temp) / "first", Path(temp) / "second"
            e.run(out1)
            e.run(out2)
            names = {p.name for p in out1.iterdir()}
            self.assertEqual(names, {"summary.json", "sweep.csv", "lhs.csv", "local_lhs.csv",
                                     "fixed_pareto.csv", "exploratory_pareto.csv",
                                     "shell_latency_pareto.csv"})
            for path in out1.iterdir():
                self.assertEqual(path.read_bytes(), (out2 / path.name).read_bytes())
            summary = json.loads((out1 / "summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["exploration"]["grid"]["n"], 6561)
            self.assertEqual(summary["exploration"]["lhs"]["fully_verified_physical"], 0)
            for gate in e.BRIDGE_GATES:
                self.assertEqual(summary["physical_bridge_gates"][gate], "unknown_not_solved")
            with (out1 / "exploratory_pareto.csv").open(newline="", encoding="utf-8") as inp:
                rows = list(csv.DictReader(inp))
                self.assertEqual(len(rows), summary["exploration"]["exploratory_pareto_count"])
                self.assertTrue(all(r["selected_closed_path_pass"] == "True" for r in rows))
                self.assertTrue(all(r["fully_verified_physical"] == "False" for r in rows))


if __name__ == "__main__":
    unittest.main()
