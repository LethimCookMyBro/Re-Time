import math
import unittest

from recoil_drive import compact_clock_budget,dust,lapse_floor,required_luminosity


class RecoilDriveTest(unittest.TestCase):
    def test_kinnersley_limit_and_charge_sign(self):
        for a in (-.15,0.,.15):
            L,z=required_luminosity(0.,2.,a,.11)
            self.assertAlmostEqual(L,3*2*abs(a))
            self.assertAlmostEqual(dust(0.,2.,a,.11,L,z),0.)
        self.assertEqual(required_luminosity(-1.,1.2,.17,-.09),required_luminosity(1.,1.2,.17,-.09))

    def test_jerk_cost_with_zero_acceleration(self):
        self.assertEqual(required_luminosity(1.,1.,0.,-.2),(.4,-1.))

    def test_interior_min_and_axis_switch(self):
        L,z=required_luminosity(1.,1.,.1,.15)
        self.assertAlmostEqual(z,0.)
        self.assertAlmostEqual(L,.03)
        for jerk in (.15-.09,.15+.09):
            L,z=required_luminosity(1.,1.,.1,jerk)
            self.assertAlmostEqual(abs(z),1.)
            self.assertAlmostEqual(L,.12)
        for a,j in ((.1,.14),(-.23,.12),(0.,.51)):
            L,z=required_luminosity(1.,1.89,a,j)
            self.assertAlmostEqual(dust(1.,1.89,a,j,L,z),0.,places=14)
            self.assertGreaterEqual(min(dust(1.,1.89,a,j,L,-1.+i/200) for i in range(401)), -1e-14)

    def test_cut_angular_bound_and_exact_ceiling(self):
        z=.28;r=1.08;q=1.;m=1.0002
        gmin=lapse_floor(q,m,r,0.)
        a=gmin/(2*(r+2*q*q/r))
        self.assertAlmostEqual(lapse_floor(q,m,r,a),0.,places=16)
        self.assertGreater(lapse_floor(q,m,r,a*z),0.)
        d=compact_clock_budget(q,r,m,2.)
        self.assertAlmostEqual(lapse_floor(q,d['static_mass_ceiling'],r,0.),0.,places=15)

    def test_positive_budget_and_semiclassical_limit(self):
        m=1-1/(2*25464.8**2)
        b=compact_clock_budget(1.,1.0063,m,2500.)
        self.assertAlmostEqual(b['minimum_cost_per_rapidity'],2.99998,places=4)
        self.assertGreater(b['auxiliary_clock_lag_ceiling'],0.)
        self.assertLess(b['auxiliary_clock_lag_ceiling']/10000,1e-6)
        for args in ((1.,1.,.9,3.),(1.,1.01,1.01,3.),(1.,1.1,1.,-1.)):
            with self.assertRaises(ValueError):compact_clock_budget(*args)

    def test_invalid_load(self):
        for args in ((1.,0.,1.,1.),(1.,1.,math.nan,0.)):
            with self.assertRaises(ValueError):required_luminosity(*args)


if __name__=='__main__':
    unittest.main()
