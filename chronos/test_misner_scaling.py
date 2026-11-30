import math
import unittest

from misner_scaling_check import scaling_case
from misner_phase import proper_time, theta_total


class ScalingTest(unittest.TestCase):
    def test_converges_to_two_closed_form_limits(self):
        for d in (.5,1.,2.):
            low=scaling_case(2,d,grid=8192)
            high=scaling_case(8,d,grid=8192)
            self.assertLess(high['relative_error'],1e-6)
            self.assertLess(high['relative_error'],low['relative_error'])
            self.assertLess(abs(high['r_received_over_mu']-math.sinh(d/2)**2),1e-7)

    def test_independent_quadratures_agree(self):
        for n in (2,4,6):
            z=scaling_case(n,1.,grid=8192)
            mu=z['mu']
            r=mu*z['r_received_over_mu']
            self.assertAlmostEqual(theta_total(r,.8,mu),n*math.pi,places=7)
            self.assertAlmostEqual(proper_time(0.,r,mu,tol=1e-12*mu)/mu,z['observer_time_remaining_over_mu'],places=7)


if __name__=="__main__":
    unittest.main()
