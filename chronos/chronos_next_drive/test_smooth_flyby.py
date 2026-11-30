import math
import unittest

import numpy as np
from smooth_flyby import Flyby

F=Flyby()
Q=F.threshold()


class SmoothFlybyTest(unittest.TestCase):
    def test_vacuum_open_collars_and_positive_radius(self):
        r,p,pp=F.throat(np.array([-.49,-.4,0.,.4,.49]))
        np.testing.assert_allclose(r[[0,1,3,4]],[.99,.9,.9,.99],atol=1e-14)
        np.testing.assert_array_equal(p[pp==0],[-1.,-1.,1.,1.])
        self.assertGreater(r[2],.5)
        self.assertGreater(pp[2],0.)

    def test_forward_and_reverse_enclosures(self):
        for v in (Q["T"]-10,Q["T"]-.001,Q["upper_enclosure_T"]+.001):
            t,x,y=F.enclosure(v)
            self.assertGreater(x*x+y*y-t*t,0.)
        for v in np.linspace(-10,50,201):
            t,x,y=F.enclosure(v,False)
            self.assertFalse(t>=0 and t*t>=x*x+y*y)
        t,x,y=F.enclosure(Q["T"])
        self.assertGreater(t,0.)
        self.assertAlmostEqual(t*t,x*x+y*y,places=11)

    def test_no_geometric_loop_when_impact_parameter_exceeds_cap(self):
        self.assertIsNone(Flyby(separation=7.).threshold())
        with self.assertRaises(ValueError):
            Flyby(separation=2.)
        with self.assertRaises(ValueError):
            Flyby(phase=8.)

    def test_closed_null_orbit_is_transmitted_at_normal_incidence(self):
        r=F.propagate(Q["chronal_time"],Q["alpha"],Q)
        self.assertLess(abs(r["j"]),1e-11)
        self.assertAlmostEqual(r["bridge"],2*F.half_length,places=12)
        self.assertAlmostEqual(r["receive"],Q["chronal_time"],places=11)
        self.assertEqual(Q["station"][1],F.separation/2)
        self.assertAlmostEqual(np.linalg.det(Q["O"]),-1.)

    def test_fixed_station_window_and_redshift_derivative(self):
        t=Q["chronal_time"]
        pre,post=[F.aim(t+i,Q) for i in (-.04,.12)]
        self.assertLess(pre["advance"],0.)
        self.assertGreater(post["advance"],.04)
        self.assertLess(abs(post["miss_x"]),1e-11)
        lo,hi=[F.aim(t+i,Q)["receive"] for i in (-1e-4,1e-4)]
        self.assertAlmostEqual((hi-lo)/2e-4,1/Q["doppler"],places=8)

    def test_stress_sum_rules(self):
        x=F.source()
        self.assertLess(x["scaled_radial_anec_4piG"],-2/F.radius)
        self.assertAlmostEqual(x["scaled_radial_anec_4piG"],x["anec_by_parts"],places=10)
        self.assertAlmostEqual(x["transverse_nec_volume_times_G"],F.half_length-F.radius,places=10)
        self.assertEqual(x["minimum_average_lapse_if_transverse_nec"],2.)
        self.assertLess(x["net_proper_energy_times_G"],-1.)

    def test_return_jacobi_map(self):
        z=F.monodromy(Q,400)
        self.assertAlmostEqual(np.linalg.det(z["one_lap"]),1/Q["doppler"],places=11)
        self.assertLess(z["rk4_max_error"],5e-10)
        self.assertGreater(max(z["eigenvalues"]),10.)


if __name__=="__main__":
    unittest.main()
