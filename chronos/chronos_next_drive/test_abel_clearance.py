import math
import unittest

import abel_clearance as g

class ClearanceTests(unittest.TestCase):
    def test_affine_static(self):
        g0 = g.affine_clock(0, 4)
        for t in (-5,-1,0,3,5):
            self.assertAlmostEqual(g0(t,2),2)
        self.assertAlmostEqual(g.required_peak_ratio(5,5),1)

    def test_fixed_exterior_asymptotic(self):
        g1=g.affine_clock(.1,4)
        self.assertAlmostEqual(g1(8,3),math.exp(.1)*3)
        self.assertAlmostEqual(g1(-8,3),3)

    def test_cross_ramp_quadrature(self):
        u,v = g.affine_clock(.1,4,128),g.affine_clock(.1,4,512)
        self.assertAlmostEqual(u(-1,8),v(-1,8),places=8)
        self.assertAlmostEqual(u(-1,8),u(-1,4.25)+u(3.25,3.75),places=8)

    def test_infeasible_inputs_do_not_turn_into_positive_bounds(self):
        for x in (-1,0,float("nan"),float("inf")):
            with self.assertRaises(ValueError):
                g.required_peak_ratio(1,x)
            with self.assertRaises(ValueError):
                g.permitted_gap_fraction(x)
            with self.assertRaises(ValueError):
                g.affine_clock(0,4)(0,x)

    def test_peak_gate_inverts_and_is_scale_invariant(self):
        for cap in (1,1.1,4,100,10**8):
            beta=g.permitted_gap_fraction(cap)
            self.assertAlmostEqual(g.required_peak_ratio(1,beta)/cap,1)
            self.assertAlmostEqual(g.required_peak_ratio(50,50*beta)/cap,1)
        self.assertEqual(g.required_peak_ratio(1,.1),100)

    def test_affine_dirichlet_equality(self):
        d = g.smooth_fixture(2.2,0,0)
        self.assertAlmostEqual(d["weighted_Q_ratio"],1,places=12)
        self.assertAlmostEqual(d["sample_max_Q_ratio"],1,places=12)
        self.assertLess(d["identity_normalized_residual"],1e-12)

    def test_curved_nonaffine_dirichlet_identity(self):
        for a,b in ((.2,0),(-.31,.20),(.62,-.18)):
            d = g.smooth_fixture(3.8,a,b)
            self.assertLess(d["identity_normalized_residual"],1e-10)
            self.assertGreater(d["weighted_Q_ratio"],1)
            self.assertGreaterEqual(d["sample_max_Q_ratio"],d["weighted_Q_ratio"])

    def test_archive_fixed_observer_changes_interpretation(self):
        rows=g.run(g.ARCHIVE)["archive_cases"]
        self.assertEqual(len(rows),6)
        r=[x for x in rows if x["case"]=="R2_d_over_d0_1" and x["delta"]==.1][0]
        self.assertEqual(r["validated_archive_samples"],604)
        self.assertAlmostEqual(r["min_mouth_lap"],3.96510191073)
        self.assertGreater(r["sample_min_exterior_affine_lap"],r["min_mouth_lap"])
        self.assertGreater(r["sample_min_exterior_affine_lap"],0)
        self.assertGreater(r["mouth_clock_only_stress_ratio_at_same_event_not_physical"],
                           r["necessary_peak_negative_chiral_stress_ratio"])

    def test_wrong_archive_rejected(self):
        from pathlib import Path
        with self.assertRaisesRegex(ValueError,"SHA-256 mismatch"):
            g.read_archive(Path(__file__))


    def test_prescribed_fixed_point_has_longer_exterior_lap(self):
        for d in (.03061,1.1733,3.12):
            r=g.static_equilibrium_motion(d,0)
            self.assertAlmostEqual(r["slope_a"],1)
            self.assertAlmostEqual(r["fraction_of_undriven_exterior_lap"],1)
            for delta in (.001,.01,.1,.9):
                c=g.static_equilibrium_motion(d,delta)
                self.assertLess(c["slope_a"],1)
                self.assertGreater(c["fraction_of_undriven_exterior_lap"],1)
                self.assertLess(abs(c["balance_residual"]),1e-10)

