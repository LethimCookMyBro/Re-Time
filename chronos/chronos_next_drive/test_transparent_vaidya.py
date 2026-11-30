import math
import unittest

from fkz_finite_core import quad
from transparent_vaidya import (ETA, OFF, ON, PULSE, Q, R0, echo, equilibrium,
                                evolve, f, fixed_radius, incoming, run)


class TransparentVaidyaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = evolve()

    def test_static_echo_and_radial_stability(self):
        sigma,p,vpp = equilibrium()
        self.assertLess(sigma,0.)
        self.assertGreater(sigma+p,0.)
        self.assertGreater(vpp,0.)
        self.assertLess(equilibrium(eta=.5)[2],0.)
        rows=run(0.)["echoes"]
        for row in rows:
            self.assertLess(abs(row["excess_vs_undriven"]),5e-8)

    def test_junction_and_exact_barotrope_oracle(self):
        d=self.data
        self.assertIsNone(d["first_marginal_seam_event"])
        self.assertLess(d["mass_b_final"],1.)
        self.assertLess(d["minimum_radius"],R0)
        self.assertLess(d["max_energy_residual"],3e-9)
        self.assertLess(d["max_normal_residual"],1e-14)
        sigma0,p0,_=equilibrium()
        c=(p0-ETA*sigma0)/(1+ETA)
        for s in (0.,1.5,2.,4.,10.,18.,24.):
            r,w,v,_,mb,_=d["at"](s)
            sig=(sigma0+c)*(R0/r)**(2*(1+ETA))-c
            b=-4*math.pi*r*sig-math.sqrt(w*w+f(incoming(v,PULSE)[0],r))
            self.assertGreater(b,0.)
            self.assertAlmostEqual(mb,r*(1+Q*Q/r**2+w*w-b*b)/2,delta=2e-9)

    def test_echo_only_differs_after_pulse_and_converges(self):
        no=evolve(0)
        before=echo(self.data,-150.)
        self.assertEqual(before,echo(no,-150.))
        driven=echo(self.data,13.)
        self.assertGreater(driven["s_return_cross"],driven["s_inward_cross"])
        self.assertGreater(driven["elapsed_station_proper"],echo(no,13.)["elapsed_station_proper"])
        fine=echo(evolve(n=4800),13.,.03)
        self.assertAlmostEqual(fine["elapsed_station_proper"],driven["elapsed_station_proper"],delta=4e-7)
        with self.assertRaisesRegex(ValueError,"within the model domain"):
            echo(self.data,self.data["max_v"]-20.)

    def test_fixed_radius_formula_and_dynamic_marginal_event(self):
        delta=.001
        self.assertGreater(f(1+delta,R0),0.)
        mb,ratio=fixed_radius(delta)
        self.assertLess(mb,1-delta)
        self.assertAlmostEqual(math.sqrt(f(1+delta,R0))+math.sqrt(f(mb,R0)),2*math.sqrt(f(1.,R0)))
        self.assertGreater(ratio,0.)
        self.assertLess(ratio,1.)
        a=run(delta)["driven"]["first_marginal_seam_event"]
        b=evolve(delta,n=4800)["first_marginal_seam_event"]
        self.assertAlmostEqual(a["s"],b["s"],delta=1e-5)
        self.assertLess(a["radial_speed"],0.)
        self.assertAlmostEqual(a["f_a"],0.,places=12)
        self.assertGreater(a["f_b"],0.)
        with self.assertRaises(ValueError):
            fixed_radius(.02)

    def test_weak_drive_linear_oscillator(self):
        delta=1e-7
        beta=math.sqrt(f(1.,R0))
        omega=math.sqrt(equilibrium()[2]/2)
        t=8.
        predicted=-quad(lambda s:incoming(s/beta,delta)[1]*math.sin(omega*(t-s)),ON*beta,OFF*beta)
        predicted/=R0*beta**2*omega
        measured=evolve(delta,n=4800)["at"](t)[0]-R0
        self.assertAlmostEqual(measured/predicted,1.,delta=.002)


if __name__ == "__main__":
    unittest.main()
