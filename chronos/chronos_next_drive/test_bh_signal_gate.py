import math
import unittest

import numpy as np

from bh_signal_gate import angular_readout, background, hamiltonian, run, symbols


def raw_angles(x, h=3e-5):
    """Independent action-basis reconstruction using numerical background derivatives."""
    def fns(y):
        j, p, _, b, db, df, s = background(y)
        q, f = 1-2*s, 1+df
        return b**1.5*j*p/q, 2*b**1.5*p/(j*q)
    j, p, _, b, db, df, s = background(x)
    q, f = 1-2*s, 1+df
    V = db*j+2*b*p
    K11 = j*j*q*q/(math.sqrt(b)*f)
    K12 = j*(2*b*f*p-q*V)/(f*math.sqrt(b))
    N12 = K12+math.sqrt(b)*j*p*(q-f)/f
    d = (-np.array(fns(x+2*h))+8*np.array(fns(x+h))-8*np.array(fns(x-h))+np.array(fns(x-2*h)))/(12*h)
    K22 = -4*d[0]+V*V/(math.sqrt(b)*f)
    N22 = -2*math.sqrt(b)-j*j*d[1]+j*db*V/(math.sqrt(b)*f)
    L = np.linalg.cholesky([[K11,K12],[K12,K22]])
    U = np.linalg.inv(L)
    return np.linalg.eigvalsh(U@np.array([[K11,N12],[N12,N22]])@U.T)


class BHSignalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = run()

    def test_whitening_against_raw_action(self):
        for x in (.375,.675,1.,2.,3.,5.,10.,-3.):
            with self.subTest(x=x):
                np.testing.assert_allclose(raw_angles(x), np.linalg.eigvalsh(symbols(x)[1]), rtol=2e-6, atol=1e-9)

    def test_radial_control_and_reflection(self):
        for x in (0.,.375,1.,2.,3.,10.,20.):
            j, p, _, b, _, df, _ = background(x)
            self.assertGreater(df, 0)
            self.assertLess(df, b-1)
            self.assertAlmostEqual(background(-x)[0], j)
            self.assertAlmostEqual(background(-x)[1], -p)
        r = self.data["radial_comparator"]
        self.assertAlmostEqual(r["tensor_minus_matter_over_tau"], .516437785826855, places=11)
        self.assertGreater(r["scalar_minus_matter_over_tau"], r["tensor_minus_matter_over_tau"])
        self.assertLess(r["tensor_minus_2R_over_tau"], 0)

    def test_actual_two_end_limits_not_angular_product(self):
        for x in (10, 20, -20):
            out = angular_readout(x)
            low, high = out["angular_speed_sq"]
            self.assertLess(low*high, 1)
            self.assertGreater(high, 1)
            self.assertLess(low, 1)
            self.assertGreater(out["fast_hrr_residue_fraction"], .99)
        low, high = angular_readout(20)["angular_speed_sq"]
        self.assertAlmostEqual((low-.5)*19, 1, places=6)
        self.assertAlmostEqual((high-1)*17/(2*math.exp(-20)), 1, places=5)

    def test_circular_ray_beats_every_matter_route_lower_bound(self):
        out = self.data["circular_characteristic"]
        x = out["orbit_r_over_tau"]
        self.assertTrue(.375 < x < 1.)
        self.assertLess(out["optical_radius_witness_over_tau"],
                        min(out["optical_radius_at_bracket_edges_over_tau"]+[math.log(3)]))
        self.assertGreater(out["lead_from_interior_witness_over_tau"], .0442)
        self.assertEqual(hamiltonian(x,0)[1], 0.)
        h = 1e-5
        rate = (hamiltonian(x+h,0)[0]-hamiltonian(x-h,0)[0])/(2*h)
        self.assertLess(abs(rate), 3e-7)
        self.assertGreater(out["local_hrr_residue_fraction"], .9)
        self.assertGreater(out["radial_linearized_growth_over_half_circle"], 4.)

    def test_short_ray_and_matter_floor_converge(self):
        coarse, fine = (self.data["short_same_end_front"], self.data["short_same_end_front_refined"])
        for key in ("receiver_r_over_tau", "receiver_azimuth_rad", "characteristic_advance_lower_estimate_over_tau"):
            self.assertAlmostEqual(coarse[key],fine[key], places=10)
        self.assertGreater(fine["characteristic_advance_lower_estimate_over_tau"], 7e-4)

    def test_antipodal_path_beats_global_matter_lower_bound(self):
        d = self.data["same_end_antipodal_characteristic"]
        self.assertGreater(d["turn_r_over_tau"], math.acosh(2)+.2)
        self.assertAlmostEqual(d["angle_rad"], math.pi, places=8)
        self.assertLess(d["angle_check_abs_error"], 1e-8)
        self.assertLess(d["travel_quadrature_abs_difference"], 1e-8)
        self.assertGreater(d["lead_estimate_over_tau"], .5097)
        for x in (0.,1.,3.,5.,15.):
            _, p, _, b, *_ = background(x)
            self.assertLess(b*p*p, 1.)

    def test_readout_excludes_degenerate_chart_and_float_tail(self):
        for x in (0., math.acosh(2), -math.acosh(2)):
            with self.assertRaises(ValueError):
                angular_readout(x)
        with self.assertRaises(ValueError):
            symbols(25)
