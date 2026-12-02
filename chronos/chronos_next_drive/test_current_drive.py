import math
import unittest

from current_drive import arm, stress_weight, synchronized_control, terminal_trace, tortoise


class CurrentArm(unittest.TestCase):
    def test_regular_green_and_passive_limit(self):
        for r in (1.0001,1.0063,1.1,1.7,3.):
            f,_,u,_,du,_=arm(r)
            horizon=math.sqrt(f)*du
            y,_=terminal_trace(r,horizon,1.)
            self.assertAlmostEqual(y/(-3*u),1.,places=13)
            passive,_=terminal_trace(r,0.,1.)
            self.assertGreater(abs(passive),abs(y))
        self.assertAlmostEqual(terminal_trace(1.000001,0.,1.)[0]/1.e-12,-5.,places=4)

    def test_stiffness_has_zero_boundary(self):
        r=1.0063
        _,critical=terminal_trace(r,0.,1.)
        self.assertLess(critical,-2.9)
        y,_=terminal_trace(r,critical+.001,1.)
        self.assertGreater(abs(y),2000*abs(terminal_trace(r,0.,1.)[0]))
        for z in (critical,critical-.01):
            with self.assertRaises(ValueError):
                terminal_trace(r,z,1.)

    def test_stress_moment_per_mass_falls_outward(self):
        self.assertTrue(all(stress_weight(r)>0 for r in (1.01,5.,8.)))
        self.assertLess(stress_weight(8.)/64,stress_weight(5.)/25)

    def test_finite_arm_light_delay(self):
        r=1.2
        h=1.e-6
        self.assertAlmostEqual((tortoise(r+h)-tortoise(r-h))/(2*h)*arm(r)[0],1.,places=8)
        self.assertGreater(tortoise(5.)-tortoise(1.0063),170.)

    def test_common_clock_and_pole_bounds(self):
        g=synchronized_control(.01,.09,.1,.01)
        for angle,lapse in zip(g['half_angles'],(.09,.1)):
            self.assertAlmostEqual(.01/math.cos(angle),lapse)
        self.assertGreater(g['same_clock_echo_at_a'],0.)
        self.assertLess(g['surface_density'],0.)
        self.assertAlmostEqual(g['same_clock_echo_at_a'],.18*g['one_way_t'])

    def test_unphysical_inputs(self):
        for r in (1.,0.,math.inf,math.nan):
            with self.assertRaises(ValueError):arm(r)
        with self.assertRaises(ValueError):synchronized_control(.01,.10,.11,.11)


if __name__=='__main__':
    unittest.main()
