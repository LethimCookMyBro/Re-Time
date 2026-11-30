import csv
import json
import math
import tempfile
import unittest
from pathlib import Path

import misner_phase as m


class GeometryTests(unittest.TestCase):
    def test_bulk_period_and_chronal_sign(self):
        alpha, period = m.cap_parameters(1)
        self.assertEqual(alpha, 2)
        self.assertAlmostEqual(period, math.pi)
        self.assertAlmostEqual(m.bulk_cap_function(1, alpha), 0)
        for r in (0.01, 0.3, 0.8, 0.99):
            self.assertLess(-m.f_interior(r, alpha * 0.01), 0)  # inverse metric g^rr

    def test_intrinsic_curvature_and_invariant_cut(self):
        mu = 0.02
        for kmax in (100, 10_000):
            r = m.rad_at_curvature(mu, kmax)
            self.assertAlmostEqual(m.curvature(r, mu)["kretschmann"] / kmax, 1)
        self.assertEqual(m.curvature(0.3, 0)["kretschmann"], 12)
        r, mu = 0.3, 0.2
        analytic = m.curvature(r, mu)
        prev_k_error = math.inf
        for h in (0.001, 0.0005, 0.00025, 0.000125, 0.0000625):
            numeric_r, numeric_k = m.numerical_curvature(r, mu, h)
            k_error = abs(numeric_k - analytic["kretschmann"])
            self.assertLess(k_error, prev_k_error / 3.85)
            prev_k_error = k_error
        self.assertLess(k_error, 6e-5)
        self.assertLess(abs(numeric_r - analytic["ricci_scalar"]), 2e-6)

    def test_remaining_proper_time_exponents(self):
        mu, r, j = 0.02, 1e-8, 0.4
        zero = m.proper_time(0, r, mu, tol=1e-23)
        angular = m.proper_time(0, r, mu, p_phi=j, tol=1e-31)
        self.assertAlmostEqual(zero / (2 * r ** 1.5 / (3 * math.sqrt(mu))), 1, places=6)
        self.assertAlmostEqual(angular / (2 * r ** 2.5 / (5 * j * math.sqrt(mu))), 1, places=6)
        self.assertAlmostEqual(m.curvature(r, mu)["excess_k"] * zero ** 4, 32 / 27, places=5)
        mu, kmax = 1e-12, 100
        edge = m.rad_at_curvature(mu, kmax)
        remaining = m.proper_time(0, edge, mu, tol=1e-14)
        self.assertAlmostEqual(remaining / edge, 1, places=5)


class ReachTests(unittest.TestCase):
    def test_model_echo_and_censor_same_observer(self):
        start, period, mu = 0.8, math.pi, 0.02
        first = m.received_echo(1, start, period, mu)
        self.assertEqual(first["status"], "model_echo_received")
        self.assertAlmostEqual(m.theta_total(first["r_received"], start, mu), period, places=10)
        self.assertAlmostEqual(first["receiver_elapsed_proper_time"], 0.857077681, places=8)
        self.assertEqual(m.received_echo(2, start, period, mu)["status"], "ends_at_singularity_before_echo")
        for kmax in (100, 10_000):
            truncated = m.received_echo(1, start, period, mu, kmax)
            self.assertEqual(truncated["status"], "censored_by_curvature_cut")
            self.assertIsNone(truncated["receiver_elapsed_proper_time"])
            _, edge = m.reach(start, mu, kmax)
            self.assertLess(m.proper_time(edge, start, mu), first["receiver_elapsed_proper_time"])
        self.assertLess(first["receiver_elapsed_proper_time"], m.proper_time(0, start, mu))
        self.assertEqual(m.received_echo(1, start, period, 10, 100)["status"],
                         "initial_event_outside_curvature_window")

    def test_threshold_equality_is_not_an_event_in_open_window(self):
        start, period = 0.8, math.pi
        for kmax, label in ((None, "singular_edge_no_event"), (100, "curvature_cut_at_echo_boundary")):
            mu = m.critical_mu(1, start, period, kmax)
            self.assertEqual(m.received_echo(1, start, period, mu, kmax)["status"], label)
            self.assertEqual(m.received_echo(1, start, period, mu * .9999, kmax)["status"], "model_echo_received")
            self.assertNotEqual(m.received_echo(1, start, period, mu * 1.0001, kmax)["status"], "model_echo_received")
        self.assertEqual(m.echo_count(2 * math.pi, math.pi), 1)

    def test_independent_angular_and_proper_quadrature(self):
        mu, start = 0.02, 0.8
        ref_angle, ref_time = m.theta_total(0, start, mu), m.proper_time(0, start, mu)
        ag, tm = m.independent_midpoint(0, start, mu, 2048)
        self.assertLess(abs(ag - ref_angle), 1e-7)
        self.assertLess(abs(tm - ref_time), 2e-7)
        low, high = m.theta_enclosure(0, start, mu)
        self.assertLess(low, ref_angle)
        self.assertGreater(high, ref_angle)
        self.assertEqual(m.echo_count(low, math.pi), m.echo_count(high, math.pi))

    def test_threshold_ratios_and_asymptotic_constant(self):
        start, period = 0.8, math.pi
        c = math.log(8 * start / (1 + math.sqrt(1 - start * start)))
        self.assertAlmostEqual(m.theta_total(0, start, 1e-10) + math.log(1e-10), c, places=8)
        for kmax, exact_ratio in ((None, math.exp(-period)), (100.0, math.exp(-3 * period))):
            ratio = m.critical_mu(6, start, period, kmax) / m.critical_mu(5, start, period, kmax)
            self.assertAlmostEqual(ratio / exact_ratio, 1, places=6)

    def test_zero_backreaction_is_separate(self):
        self.assertTrue(math.isinf(m.theta_total(0, 0.8, 0)))
        self.assertEqual(m.curvature(0.001, 0)["kretschmann"], 12)
        self.assertAlmostEqual(m.proper_time(0, 0.8, 0), math.asin(0.8))
        result = m.received_echo(3, 0.8, math.pi, 0)
        x = 0.8 / (1 + math.sqrt(1 - 0.8 ** 2)) * math.exp(-3 * math.pi)
        self.assertAlmostEqual(result["r_received"], 2 * x / (1 + x * x), places=12)

    def test_invalid_inputs(self):
        for callable_, args in (
            (m.curvature, (0, 0.1)), (m.reach, (0, 0.1)),
            (m.reach, (0.8, -0.1)), (m.reach, (0.8, 0.1, 12)),
            (m.received_echo, (0, 0.8, math.pi, 1)), (m.theta_total, (0.8, 1, 1)),
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                callable_(*args)


class DataTests(unittest.TestCase):
    def test_build_and_read_artifacts(self):
        with tempfile.TemporaryDirectory() as p:
            root = Path(p)
            m.build(root)
            out = json.loads((root / "misner_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(out["phase_rows"], out["darboux_count_confirmed"])
            self.assertEqual(out["physical_phase_status"]["ctc_or_chronology_horizon"], "not_in_chronal_component")
            for name, count in (("misner_phase.csv", 183), ("misner_thresholds.csv", 18)):
                with (root / name).open(encoding="utf-8", newline="") as f:
                    self.assertEqual(len(list(csv.DictReader(f))), count)


if __name__ == "__main__":
    unittest.main()
