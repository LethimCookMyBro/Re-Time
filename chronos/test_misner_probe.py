import csv
import json
import math
import tempfile
import unittest
from pathlib import Path

import misner_probe as p


class RayAndPotentialTests(unittest.TestCase):
    def test_frequency_matches_coordinate_contraction(self):
        r, mu, j, pc, pa = 0.3, 0.08, -4, 0.2, -0.4
        f = p.metric_factor(r, mu)
        ur = -math.sqrt(pc ** 2 + f * (1 + pa ** 2 / r ** 2))
        k_r_cov = abs(j) / (r * math.sqrt(f))
        self.assertAlmostEqual(p.ray_frequency(r, mu, j, pc, pa),
                               -(k_r_cov * ur + j * pa / r ** 2))

    def test_local_frequency_asymptotics_depend_on_observer(self):
        r, mu, j, pc, pa = 1e-9, 0.02, 4, 0.4, 0.3
        self.assertAlmostEqual(p.ray_frequency(r, mu, j) * r, abs(j))
        self.assertAlmostEqual(p.ray_frequency(r, mu, j, pc, pa), abs(j) / (2 * pa), places=6)
        self.assertAlmostEqual(p.ray_frequency(r, mu, j, pc, -pa) * r ** 2, 2 * abs(j) * pa)
        self.assertGreater(p.ray_frequency(r, mu, j, pc, -pa), 1e17)

    def test_optical_potential_at_fixed_q_and_double_scaling(self):
        q, r = .02, 1e-9
        zeta = p.optical_angle(0, r, q)
        self.assertAlmostEqual(p.optical_potential(r, q) * zeta ** 2, 3 / 4, places=6)
        delta, q = .08, 1e-11
        r = q * math.sinh(delta / 2) ** 2
        self.assertAlmostEqual(p.optical_potential(r, q), p.limiting_potential(delta), places=10)
        self.assertGreater(p.optical_potential(r, q) / 6 ** 2, 1)
        self.assertLess(p.optical_potential(r, q) / 48 ** 2, 0.06)

    def test_optical_arrival_radius_against_prior_benchmark(self):
        r = p.radius_for_angle(math.pi, 0.02)
        self.assertAlmostEqual(r, 0.03361019168770028, places=10)
        self.assertAlmostEqual(p.optical_angle(r, 0.8, .02), math.pi, places=12)


class ScalarTests(unittest.TestCase):
    def test_original_kg_matches_canonical_normalization(self):
        modes = [2, 7]
        for r_states, raw in zip(p.mode_states(.8, [.22, .012], .02, modes, 2200),
                                 p.mode_states(.8, [.22, .012], .02, modes, 2200, "radial_flux")):
            for (v, vdot), (other, odot), m in zip(r_states, raw, modes):
                self.assertLess(abs(v - other), 2e-9)
                self.assertLess(abs(vdot - odot), 2e-8)
                self.assertAlmostEqual((v.conjugate() * vdot).imag / (-2 * m), 1, places=8)

    def test_rk4_converges(self):
        high = p.mode_states(.8, [.025], .02, [12], 3000, "radial_flux")[0][0][0]
        errors = [abs(p.mode_states(.8, [.025], .02, [12], d)[0][0][0] - high)
                  for d in (96, 192, 384)]
        for a, b in zip(errors, errors[1:]):
            self.assertGreater(a / b, 14)
            self.assertLess(a / b, 18)

    def test_bad_inputs(self):
        for callable_, args in (
            (p.ray_frequency, (.3, .2, 0)), (p.optical_potential, (0, .2)),
            (p.radius_for_angle, (25, .02)), (p.optical_angle, (.2, .3, .02, 5)),
            (p.mode_states, (.8, [.2, .3], .02, [1], 100)),
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                callable_(*args)

    def test_build_and_read_artifacts(self):
        with tempfile.TemporaryDirectory() as name:
            out = Path(name)
            p.build(out)
            result = json.loads((out / "misner_probe_summary.json").read_text(encoding="utf-8"))
            self.assertLess(result["both_formulations_max_mode_abs_agreement_v"], 5e-8)
            self.assertLess(result["max_relative_wronskian_error"], 1e-8)
            self.assertLess(result["lower_curvature_control"]["intrinsic_curvature_at_winding"], 100)
            near = result["point_data_at_geometric_winding"]
            self.assertGreater(near[0]["kg_minus_ray_complex_abs"], near[1]["kg_minus_ray_complex_abs"])
            last = result["nonuniformity_at_successive_windings"][-1]
            self.assertAlmostEqual(last["kg_Q_over_j_squared_mode3"], last["limit_Q_over_j_squared_mode3"],
                                   places=6)
            with (out / "misner_probe_packet.csv").open(encoding="utf-8", newline="") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), result["packet_rows"])
            self.assertEqual(len(rows), 62)


if __name__ == "__main__":
    unittest.main()
