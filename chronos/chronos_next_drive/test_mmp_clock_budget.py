import math
import unittest

import numpy as np

from mmp_clock_budget import inspiral, pn_rates, run, shell_local, stationary


class ClockBudget(unittest.TestCase):
    def test_equal_orbit_and_fixed_charge_asymmetry(self):
        a,b,d=1.0002,.9998,2000.
        self.assertEqual(np.diff(pn_rates(1.,1.,d))[0],0.)
        rate=pn_rates(a,b,d)
        ref=(3+1/(a*b))*(a-b)/(2*d)
        self.assertAlmostEqual((rate[0]-rate[1])/ref,1.,places=8)
        np.testing.assert_allclose(rate,pn_rates(b,a,d)[::-1],atol=0.)

    def test_finite_branch_hellmann_feynman_force(self):
        q,g,d=2**19,.3,2.e8
        x=stationary(q,g,d)
        self.assertLess(abs(x["station_residual"]),1.e-12)
        self.assertGreater(x["ell"],x["ell0"])
        self.assertGreater(x["y"],1.)
        self.assertLess(x["binding"],math.pi*g*g/(math.pi*q)/(6*(math.pi*x["ell"]+d)))
        eps=.0001*d
        grad=(stationary(q,g,d-eps)["binding"]-stationary(q,g,d+eps)["binding"])/(2*eps)
        self.assertAlmostEqual(d*d*grad/x["orbital_force_correction"],1.,places=8)

    def test_exact_em_time_and_budget_for_both_regimes(self):
        for x in run(16,96).values():
            t0=x["T_orbit_only"]
            self.assertGreaterEqual(x["T_inspiral"]/t0,1.-2.e-12)
            self.assertLessEqual(x["T_inspiral"]/t0,1.+x["g"]**2/(24*x["q"])+2.e-12)
            self.assertLess(x["fixed_ratio_to_floor"],x["analytic_fixed_bound"])
            self.assertLess(x["adaptive_ratio_to_floor"],x["analytic_adaptive_bound"])
            self.assertGreaterEqual(x["proper_clock_budget_adaptive"],x["proper_clock_budget_fixed"])
            self.assertLess(x["shortcut_threshold"],x["optimistic_loop_threshold"])
            self.assertLess(x["max_orbital_parameter"],.05)
        self.assertEqual(inspiral(2**19,.3,1.e7,8.e6,fraction=0.,n=8)["proper_clock_budget_fixed"],0.)

    def test_shell_matches_both_sides_and_satisfies_dec(self):
        R,deficit,bias=20.,.023,.05
        s=shell_local(R,deficit,bias)
        m=1-deficit
        mp=m+s["shell_mass"]
        a=math.sqrt(1-2*m/R+1/R**2)
        b=math.sqrt(1-2*mp/R+1/R**2)
        sigma=(a-b)/(4*math.pi*R)
        p=((mp/R**2-1/R**3)/b-(m/R**2-1/R**3)/a+(b-a)/R)/(8*math.pi)
        self.assertAlmostEqual(b/a,1-bias)
        self.assertAlmostEqual(s["sigma_G"],sigma)
        self.assertAlmostEqual(s["pressure_sigma"],p/sigma)
        self.assertTrue(s["dec_on_shell"] and s["no_exterior_horizon"])
        tiny=shell_local(30.,1.e-36,1.e-38)
        self.assertGreater(tiny["shell_mass"],0.)
        self.assertGreater(tiny["sigma_G"],0.)

    def test_stationary_clock_dilation_is_not_transfer_phase(self):
        N_A,N_B,T=.8,1.,3.
        # The static link's arrival proper time at B is N_B(t+T).
        link=lambda tau_A: N_B*(tau_A/N_A+T)
        for t in (0.,50.,1.e5):
            self.assertAlmostEqual(link(N_A*t)/N_B-t,T)
        fake=lambda tau_A: tau_A+T
        self.assertLess(fake(N_A*50)/N_B,50.)
        self.assertNotAlmostEqual((fake(N_A*10)-fake(0.))/N_B,10.)


if __name__=="__main__":
    unittest.main()
