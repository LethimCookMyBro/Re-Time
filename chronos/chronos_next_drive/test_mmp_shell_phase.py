import math
import unittest

import numpy as np

from mmp_shell_phase import cycle, geometry, shape


class MovingShellPhase(unittest.TestCase):
    def test_signed_pressure_and_clock_rate_against_raw_junction(self):
        R,v,acc,m,added=16.,-.2,.014,.98,.15
        ap=math.sqrt(1-2*(m+added)/R+1/R**2+v*v)
        am=math.sqrt(1-2*m/R+1/R**2+v*v)
        sigma=(am-ap)/(4*math.pi*R)
        p=((acc+(m+added)/R**2-1/R**3)/ap-
           (acc+m/R**2-1/R**3)/am+(ap-am)/R)/(8*math.pi)
        a,b,delta,s,rat=geometry(R,v,acc,m,added)
        self.assertAlmostEqual(a,am/(am*am-v*v))
        self.assertAlmostEqual(b,ap/(ap*ap-v*v))
        self.assertAlmostEqual(b-a,delta)
        self.assertAlmostEqual(s,sigma)
        self.assertAlmostEqual(rat,p/sigma)

    def test_exact_closed_motion_and_positive_surface_energy(self):
        s=np.array([0,200,360,960,1120,1350],dtype=float)
        R,v,acc=shape(s)
        np.testing.assert_allclose(R,[30,30,12,12,30,30])
        self.assertEqual(max(abs(v))+max(abs(acc)),0.)
        r=cycle(.5)
        self.assertGreater(r["min_sigma_G"],0.)
        self.assertLess(r["max_abs_pressure_over_sigma"],.08)

    def test_sync_phase_remains_while_roundtrip_delay_does_not(self):
        r=cycle(.25)
        self.assertLess(r["phase_after"],-7.)
        self.assertAlmostEqual(r["phase_after"],r["phase_measured"],places=8)
        self.assertAlmostEqual(r["early_echo"],r["after_echo"],places=8)
        self.assertGreater(r["maximum_echo"],r["early_echo"]+.5)
        self.assertGreater(r["minimum_echo"],89.)
        self.assertGreater(r["minimum_arrival_slope"],0.)
        self.assertAlmostEqual(r["proper_echo_early"],r["proper_echo_after"],places=8)

    def test_weak_drive_does_not_cancel_into_rounding_and_energy_converges(self):
        weak=cycle(.25,added=8.e-10)
        self.assertLess(weak["phase_after"],-3.e-8)
        self.assertAlmostEqual(weak["phase_after"],weak["phase_measured"],places=10)
        self.assertGreater(cycle(.5)["conservation_relative"]/cycle(.25)["conservation_relative"],3.9)
        with self.assertRaises(ValueError):
            geometry(1.05,0.,0.,.98,.15)


if __name__=="__main__":
    unittest.main()
