import math
import unittest

from fgm_axial_retarded import Dihole, run


class AxialRetardedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.charged=run(.2)

    def test_retarded_receiver_and_discrete_work(self):
        a=self.charged
        self.assertGreater(a["receiver_twist"]["peak_abs"],5e-8)
        self.assertGreater(a["receiver_em"]["peak_abs"],1e-9)
        self.assertGreater(a["receiver_twist"]["one_percent_t"],15.)
        self.assertLess(a["max_abs_twist_before_t10"],1e-24)
        self.assertLess(a["net_torque_shape_residual"],1e-13)
        self.assertLess(a["energy_work_error_relative"],1e-12)

    def test_common_precursor_and_reflected_commands(self):
        a, b, off=self.charged,run(.2,amplitude=-1e-3),run(.2,amplitude=0.)
        self.assertEqual(a["peak_reduced_energy"],b["peak_reduced_energy"])
        for key in ("receiver_twist","receiver_em"):
            self.assertEqual(a[key]["peak_signed"],-b[key]["peak_signed"])
            self.assertIsNone(off[key]["one_percent_t"])
            self.assertEqual(off[key]["peak_abs"],0.)
        self.assertEqual(a["guided_ribbon"]["axial_holonomy"],-b["guided_ribbon"]["axial_holonomy"])
        self.assertEqual(a["chord_optical_time"],b["chord_optical_time"])

    def test_neutral_seed_decouples_em(self):
        d=run(.4,d=Dihole(1.,6.,1.,.998))
        self.assertGreater(d["receiver_twist"]["peak_abs"],0.)
        self.assertEqual(d["receiver_em"]["peak_abs"],0.)

    def test_grid_and_finite_boundary_sensitivity(self):
        a, b, pad=self.charged,run(.4),run(.2,pad=1.6)
        self.assertLess(abs(a["receiver_twist"]["peak_t"]-b["receiver_twist"]["peak_t"]),.7)
        self.assertAlmostEqual(a["guided_ribbon"]["axial_holonomy"],pad["guided_ribbon"]["axial_holonomy"],delta=1e-17)
        self.assertGreater(abs(a["guided_ribbon"]["axial_holonomy"]),5e-8)
        self.assertGreater(a["guided_ribbon"]["common_base_arrival_t"],20.)

    def test_kerr_newman_twist_coefficient(self):
        # In slow KN, omega_t=-a (2 M r-Q^2)/r^4 and p=a Q sin^2(theta)/r.
        m, q, spin, theta=1.,.7,.001,1.1
        for r in (3.,7.,11.):
            lam=r*math.sin(theta)
            omega_r=spin*(6*m/r**4-4*q*q/r**5)
            p=spin*q*math.sin(theta)**2/r
            chi_theta=lam**3*r*omega_r+4*p*q*math.sin(theta)
            self.assertAlmostEqual(chi_theta,6*m*spin*math.sin(theta)**3)


if __name__ == "__main__":
    unittest.main()
