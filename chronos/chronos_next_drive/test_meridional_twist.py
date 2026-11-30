import math
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss

from meridional_twist import PSI_ENERGY_REF, angular, calibration, constant_drive_control, tov


class MeridionalTwistTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.full = calibration(.02,8,4)
        cls.half = calibration(.02,8,4,.5)

    def test_background_and_published_stream_units(self):
        row=self.full
        self.assertAlmostEqual(row['R_areal_km'],14.16433456,delta=.00003)
        self.assertAlmostEqual(row['R_proper_km'],15.76956434,delta=.00003)
        self.assertAlmostEqual(row['rest_mass_solar'],1.50839,delta=.00003)
        self.assertGreater(row['rest_mass_solar'],row['ADM_mass_solar'])
        self.assertAlmostEqual(16*math.pi*PSI_ENERGY_REF,.00373537944773945,delta=1e-14)
        self.assertLess(row['central_sound_speed_c'],1.)
        with self.assertRaises(ValueError):
            tov(0.)

    def test_coupling_cannot_be_treated_as_separable_in_angle(self):
        mu,w=leggauss(16)
        _,D=angular(mu,np.array([1,3]))
        X=(1-mu**2)[:,None]*D
        C=X.T@(w[:,None]*X)
        self.assertAlmostEqual(C[0,0],.8,delta=1e-12)
        self.assertLess(C[0,1],-.2)
        row=self.full
        self.assertLess(row['galerkin_residual'],1e-9)
        self.assertGreater(row['eigenvalue_lambda'],0.)
        self.assertLess(row['eigenvalue_lambda'],.86*row['eigenvalue_without_twist'])

    def test_constant_drive_against_independent_finite_volume(self):
        row=constant_drive_control()
        self.assertAlmostEqual(row['psi_baryon_max'],3.98872859e-5,delta=3e-11)
        self.assertAlmostEqual(row['speed_max'],.00914143419,delta=3e-6)
        self.assertLess(row['max_V2_twist_potential'],2.)

    def test_sign_of_clock_return_and_global_frozen_metric_bound(self):
        r=self.full
        self.assertLess(r['max_twist_to_matter_sampled'],r['global_twist_to_matter_bound'])
        self.assertLess(r['global_twist_to_matter_bound'],.003)
        self.assertLess(r['sampled_N_times_shift'],r['global_shift_bound_frozen_metric'])
        self.assertLess(r['global_shift_bound_frozen_metric'],.02)
        self.assertAlmostEqual(r['meridional_loop_flatter_null_proper_us'],151.637,delta=.004)
        self.assertAlmostEqual(r['meridional_loop_sagnac_us'],.36907,delta=.0004)

    def test_amplitude_scaling_of_clock_and_null_source(self):
        a,b=self.full,self.half
        self.assertAlmostEqual(b['meridional_loop_sagnac_us'],a['meridional_loop_sagnac_us']/2,delta=1e-12)
        self.assertAlmostEqual(b['max_twist_to_matter_sampled'],a['max_twist_to_matter_sampled']/4,delta=1e-12)
        self.assertGreater(b['meridional_loop_flatter_null_proper_us'],a['meridional_loop_flatter_null_proper_us'])
