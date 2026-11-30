import math
import unittest

from edge_causal_gate import edge_arrivals, matched_annuli, milne_side_streams, radial_bump


class EdgeCausalGateTests(unittest.TestCase):
    def test_diagonal_optimality_and_clock_not_just_coordinate(self):
        results = edge_arrivals(steps=256,nodes=48)
        cert = results["certificate"]
        self.assertLess(cert["angular_penalty_C_times_F0_fourth"],4.)
        last = 1.
        for row in results["rows"]:
            f = row["remaining_proper_clock_fraction"]
            R = row["edge_rapidity"]
            t_coord = row["F_hit"]/cert["F0"]
            self.assertLess(f,last)
            self.assertGreaterEqual(t_coord,math.exp(-R)-1e-14)
            self.assertGreater(f,t_coord)
            self.assertAlmostEqual(f+row["elapsed_proper_clock_fraction"],1.)
            self.assertLess(row["relative_correction_to_flat"],1e-4)
            last = f

    def test_two_incoming_geometries_differ_only_inside_positive_shell(self):
        for r in (0.,1.99,2.,2.8,3.,30.):
            self.assertEqual(radial_bump(r),(0.,0.,0.))
        r = matched_annuli()
        self.assertGreaterEqual(r["numeric_density_floor_relative_to_taper"],1.)
        self.assertGreater(r["shell_center_density_plus"],r["shell_center_density_minus"])
        self.assertGreater(r["incoming_Ruu_difference_at_shell_center"],0)
        self.assertAlmostEqual(r["numeric_monopole_difference"],0.,delta=2e-13)
        self.assertLess(r["laplacian_fd_error"],2e-8)
        self.assertAlmostEqual(r["same_inner_lens"],.4)

    def test_side_streams_on_same_prepared_clock_and_finite_coverage(self):
        m = milne_side_streams(steps=256)
        self.assertGreater(m["actual_front_rapidity"],m["common_prepared_bore_rapidity"])
        self.assertGreater(m["two_stream_terminal_elapsed"],m["pulse_contact_elapsed"])
        self.assertLess(m["two_stream_terminal_elapsed"],m["one_stream_regular_at_reference_clock"])
        self.assertGreater(m["two_stream_terminal_margin_before_reference"],.02)
        self.assertLess(m["preparation_aperture_upper"],m["witness_flat_top_radius"])
        self.assertTrue(m["both_streams_nonzero_at_terminal"])
        self.assertGreater(m["two_stream_limit_K_times_area_cubed"],0.)
