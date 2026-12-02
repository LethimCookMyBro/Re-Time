import unittest
from math import exp, sqrt

import numpy as np

from collapse_shell_gate import Shell, collar_wave, shell_cutoff, shell_geometry
from kerr_packet_gate import Kerr, scatter
from kerr_retarded_gate import corner_sphere, kerr_run, moments, optical_advance


class FiniteVGate(unittest.TestCase):
    def test_null_cut_reaches_equatorial_bound(self):
        k=Kerr(.8)
        self.assertAlmostEqual(optical_advance(k),.252337229169206,places=11)
        for r in np.linspace(k.rm,k.rp,17):
            s,delta=k.S(r),k.delta(r)
            p=k.a**2/(s+sqrt(s*s-k.a**2*delta))
            self.assertAlmostEqual(k.a**2-2*s*p+delta*p*p,0.,places=13)
            self.assertGreater(s-delta*p,0.)

    def test_positive_laplace_gain_is_resolved_and_bracketed(self):
        a=kerr_run(.8)
        b=kerr_run(.8,36,9600,28.)
        self.assertAlmostEqual(exp(b['log_gain']),2.36395795,places=6)
        self.assertLess(a['log_gain_lower'], b['log_gain_lower'])
        self.assertLess(b['log_gain_upper'], a['log_gain_upper'])
        self.assertLess(b['log_gain_upper']-b['log_gain_lower'],.005)
        self.assertLess(abs(a['log_gain']-b['log_gain']),1e-7)
        self.assertGreater(kerr_run(.05)['log_gain_lower'],12)

    def test_slow_spin_is_not_a_small_intrinsic_corner(self):
        k=Kerr(.01)
        below=corner_sphere(k,.9*k.rm)
        at=corner_sphere(k,k.rm)
        trapped=corner_sphere(k,1.1*k.rm)
        fixed=corner_sphere(k,.2)
        refined_fixed=corner_sphere(Kerr(.005),.2)
        self.assertGreater(below['normalized_equatorial_curvature'],2e9)
        self.assertLess(abs(refined_fixed['normalized_equatorial_curvature']-1.),.01)
        self.assertLess(abs(refined_fixed['normalized_equatorial_curvature']-1.),
                        .27*abs(fixed['normalized_equatorial_curvature']-1.))
        self.assertGreater(below['expansion_out'],0.)
        self.assertAlmostEqual(at['expansion_out'],0.)
        self.assertLess(trapped['expansion_out'],0.)
        self.assertLess(below['expansion_in'],0.)

    def test_compact_notch_equal_flux_is_not_a_reflection_notch(self):
        k=Kerr(.8)
        m=moments(k)
        self.assertAlmostEqual(m['notch_to_base_flux'],1.,places=13)
        self.assertLess(m['matched_notch_moment_relative_to_base'],1e-14)
        self.assertAlmostEqual(m['timing_residue_over_single_delayed_lobe'],.00149887556229,places=12)
        with self.assertRaises(ValueError):
            moments(k,width=1.2,delay=1.)
        w=np.array([.035,.08,.12])
        _,B,_,_=scatter(k,w)
        # The exact notch at s=kappa does not vanish at real frequencies.
        test=B*w*(m['notch_early_ratio']-np.exp(1j*1.25*w))
        self.assertGreater(np.abs(test).min(),.02)

    def test_shell_junction_passage_not_an_initial_boundary(self):
        k=Shell()
        g=shell_geometry(k)
        self.assertAlmostEqual(k.rm-k.turn,(k.rm-k.mass)**2/(2*(1-k.mass)),places=13)
        self.assertAlmostEqual(k.beta(k.rm),(k.rm**2-k.mass**2)/(2*k.rm*k.mass),places=12)
        self.assertLess(g['v_shell_cross'],g['v_drive'])
        self.assertLess(g['v_drive'],g['v_cross'])
        self.assertLess(g['v_cross'],g['v_end'])
        self.assertLess(g['v_end'],g['v_bounce'])
        self.assertGreater(g['right_of_shell_future_lower'],.00045)
        self.assertLess(g['initially_comoving_short_jacobi_bound'],2.23e-5)
        self.assertAlmostEqual(g['drive_v_threshold'],.51469245528757,places=10)
        self.assertLess(g['drive_v_threshold'],.55)
        self.assertGreater(shell_cutoff(k,.3985)['drive_v_threshold'],.55)
        with self.assertRaises(ValueError):
            Shell(mass=.41)

    def test_sourced_collar_is_retarded_and_has_finite_measured_load(self):
        k=Shell()
        g=shell_geometry(k)
        p=collar_wave(k,g,300,80)
        q=collar_wave(k,g,600,160)
        blank=collar_wave(k,g,300,80,0.)
        minus=collar_wave(k,g,300,80,-.1)
        self.assertEqual(p['at_launch'],0.)
        self.assertEqual(blank['proper_exposure'],0.)
        self.assertEqual(p['proper_exposure'],minus['proper_exposure'])
        self.assertEqual(p['at_end'],-minus['at_end'])
        self.assertLess(q['at_end'],-9e-5)
        self.assertGreater(q['wave_exit_gap'],g['right_of_shell_future_lower'])
        self.assertGreater(q['at_inner_proper_density'],0.)
        self.assertLess(abs(p['proper_exposure']-q['proper_exposure']),7e-13)


if __name__=='__main__':
    unittest.main()
