import unittest

import numpy as np

from fgm_dynamical_source import AMP, solve


class FgmDynamicalSourceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.coarse = solve(.2)
        cls.medium = solve(.1)

    def test_equal_preparation_causal_support_and_work_balance(self):
        for row in (self.coarse,self.medium):
            self.assertEqual(*row["initial_total_energies"])
            self.assertEqual(row["max_prefront_detector_contrast"],0.)
            self.assertGreater(row["minimum_sampled_local_phi_mass_squared"],0.)
            self.assertGreater(row["peak_phi_contrast"],1e-7)
            self.assertNotEqual(row["weighted_static_density_proper_time_contrast"],0.)
            self.assertGreater(row["max_phi_phase_work_difference"],0.)
        self.assertLess(max(self.medium["total_energy_relative_drift"]),max(self.coarse["total_energy_relative_drift"])/2)
        self.assertLess(self.medium["max_phi_phase_work_residual"],self.medium["max_phi_phase_work_difference"])

    def test_no_coupling_or_no_reference_has_no_detector_contrast(self):
        for row in (solve(.2,gamma=0.),solve(.2,reference=False)):
            self.assertEqual(row["peak_phi_contrast"],0.)
            self.assertEqual(row["peak_static_energy_density_contrast"],0.)
            self.assertEqual(row["max_phi_phase_work_difference"],0.)

    def test_tangent_solve_matches_both_signs_at_weak_coupling(self):
        plus_minus = np.array(solve(.2,gamma=1.)["sensor_trace_t_delta_phi_delta_rho"])[:,1:]
        tangent = np.array(solve(.2,gamma=0.,born=True)["sensor_trace_t_delta_phi_delta_rho"])[:,1:]
        error = np.max(abs(plus_minus-tangent),axis=0)/np.max(abs(tangent),axis=0)
        self.assertTrue(np.all(error < 1e-4),error)

    def test_half_amplitude_reduces_stress_contrast_by_about_eight(self):
        row = solve(.2,amplitude=AMP/2)
        ratio = row["peak_static_energy_density_contrast"]/self.coarse["peak_static_energy_density_contrast"]
        self.assertAlmostEqual(ratio,1/8,delta=.002)
