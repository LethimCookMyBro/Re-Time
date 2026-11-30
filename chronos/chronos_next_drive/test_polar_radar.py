import math
import unittest

import numpy as np

from polar_radar import (A, COMMAND, EPS, W0, common_mass, dec_bound, echo,
                         fgm_transplant_defect, integrate, kernel, nodes, pulse, results)


class PolarRadarTests(unittest.TestCase):
    def test_exact_finite_source_convolution(self):
        x,w=nodes(48)
        y=(x[:,None]+1)/2
        r=6.
        dist=np.sqrt(r*r+y*y-2*r*y*x[None,:])
        f=pulse(r+2-dist)[:,:,2]
        direct=math.pi*W0*np.sum(w[:,None]*w[None,:]*y*y*(1-y*y)**4*f/dist)
        self.assertAlmostEqual(r*direct,kernel(2.)[2],places=13)
        self.assertAlmostEqual(integrate(lambda s:math.pi*W0/5*(1-s*s)**5,-1.,1.),1.,places=13)

    def test_causal_first_front_and_absolute_return(self):
        self.assertLess(COMMAND+1,0.)
        for te in (-2.,0.,1.):
            d=echo(te)
            self.assertLessEqual(d["flat_reference_receive"],A-1)
            self.assertEqual(d["delta_elapsed"],0.)
        self.assertLess(echo(2.)["delta_elapsed"],0.)
        self.assertGreater(echo(10.)["driven_weak_field_elapsed"],7.9)
        self.assertEqual(echo(10.,q=0.)["delta_elapsed"],0.)

    def test_invariant_radar_sign_and_clock_memory(self):
        for te in (2.,4.,7.25,10.,18.):
            a,b=echo(te),echo(te,eps=-EPS)
            self.assertLess(a["delta_elapsed"],0.)
            self.assertEqual(a["delta_elapsed"],-b["delta_elapsed"])
            self.assertAlmostEqual(a["delta_elapsed"],a["curvature_delta_elapsed"],delta=2e-19)
            self.assertAlmostEqual(a["light_only"],a["light_only_endpoint_check"],delta=2e-19)
        a=echo(10.,n=48)
        self.assertGreater(a["light_only"],0.)
        self.assertAlmostEqual(a["delta_elapsed"],echo(10.)["delta_elapsed"],delta=2e-19)
        self.assertAlmostEqual(echo(7.25)["light_only"],0.,delta=1e-19)
        self.assertEqual(echo(18.)["light_only"],0.)
        self.assertNotEqual(echo(18.)["free_endpoint_motion"],0.)

    def test_energy_and_curved_transfer_residual(self):
        d=results()
        self.assertGreater(dec_bound()["strict_flat_dec_margin"],0.)
        self.assertLess(common_mass(),dec_bound()["common_mass_upper_bound"])
        self.assertGreater(d["leading_radiated_energy"],0.)
        self.assertTrue(.5<d["finite_size_energy_factor"]<.7)
        a,b=fgm_transplant_defect(),fgm_transplant_defect(.0025)
        self.assertGreater(math.hypot(a[0],a[2]),.008)
        for x,y in zip(a,b):
            self.assertAlmostEqual(x,y,delta=3e-9)
        with self.assertRaises(ValueError):
            echo(2.,eps=1.)
        with self.assertRaises(ValueError):
            echo(100.)


if __name__ == "__main__":
    unittest.main()
