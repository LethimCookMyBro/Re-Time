import unittest

import numpy as np

from fgm_stiffness_response import canonical_check, profile, RIGHT


class FgmStiffnessResponseTest(unittest.TestCase):
    def test_negative_fixed_prefix_but_positive_live_and_final_state_totals(self):
        q, stress, _, w = profile(2048)
        lo, hi = RIGHT[0]-RIGHT[1], RIGHT[0]+RIGHT[1]
        self.assertTrue(np.all(stress[(q<lo)|(q>hi)]==0))
        self.assertLess(w["fixed_cut_affine_coefficient_times_L"],-5.)
        self.assertGreater(w["live_half_affine_coefficient_times_L"],1.)
        self.assertGreater(w["free_final_state_full_affine_coefficient_times_L"],w["live_half_affine_coefficient_times_L"])
        self.assertLess(w["energy_pair_crosscheck_error"],1e-9)
        self.assertLess(w["commutator_crosscheck_error"],1e-12)
        self.assertGreaterEqual(w["min_moebius_prefix_coefficient"],-1e-10)
        self.assertLess(w["moebius_remix_error"],1e-6)
        self.assertLess(w["smooth_gate_mean_coefficient_times_L"],-4.)
        self.assertGreater(w["smooth_gate_vacuum_rms_times_L"],1.)

    def test_separable_pulse_is_positive_and_removing_relative_phase_kills_gain(self):
        _, stress, _, sep = profile(1024,separable=True)
        self.assertGreaterEqual(stress.min(),0.)
        self.assertEqual(sep["local_contact_peak"],0.)
        self.assertGreater(profile(1024,flip=True)[-1]["fixed_cut_affine_coefficient_times_L"],0.)

    def test_independent_canonical_drive_agrees_on_signs_and_chiral_energy(self):
        got = canonical_check(24,260,.005)
        self.assertLess(got["fixed_cut_affine_divided_by_epsilon_squared_times_L"],-2.)
        self.assertGreater(got["live_half_affine_divided_by_epsilon_squared_times_L"],1.)
        self.assertAlmostEqual(got["chiral_energy_divided_by_epsilon_squared"],.35641763,delta=.001)
        self.assertLess(got["CCR_error"],1e-7)
