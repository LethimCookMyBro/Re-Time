import math
import unittest

from shell_payload import compact_example, cross, decoder_bound, evolve, weak_drive_cap
from shell_front import lapse
from retarded_receiver import run as receiver_benchmark


class PayloadTests(unittest.TestCase):
    def test_dtr_mass_product_and_continuous_relative_jump(self):
        m,q,r,E=1.,.8,2.2,.012
        for d in (-.01,0.,.05):
            behind,E_after=cross(m,q,r,E,d)
            f=lambda mass:lapse(mass,q,r)
            self.assertAlmostEqual(f(m)*f(behind),f(m-E)*f(m+d),places=14)
            self.assertAlmostEqual(E/f(m),E_after/f(m+d),places=14)
        with self.assertRaises(ValueError):
            cross(m,q,r,E,.4)

    def test_global_finite_mass_balance_for_two_jumps(self):
        m,q,E=1.,.8,.0016
        first,e=cross(m,q,2.1,E,-.01)
        second,out=cross(m-.01,q,3.,e,.011)
        self.assertGreater(out/E,1.02)
        self.assertAlmostEqual((first-(m-E))+(second-first)+(out-E),.001,places=14)

    def test_static_no_gain_and_weak_cap(self):
        for a in (2.,1.60001):
            result=evolve(a=a,eps=0.,steps=600)
            self.assertAlmostEqual(result["exit_to_entry_energy"],1.,delta=2e-10)
            self.assertLess(result["exit_payload_relative_lapse_jump"],.01*a/8)
            self.assertAlmostEqual(result["exit_geo_energy_at_cap"],result["uniform_weak_drive_exit_cap"],places=12)

    def test_signed_pulse_proper_delay_can_reverse_without_removing_energy_gain(self):
        a=evolve(eps=.01,steps=1200)
        b=evolve(eps=.02,steps=1200)
        self.assertGreater(a["delta_m_outside"],0)
        self.assertGreater(b["delta_m_outside"],0)
        self.assertGreater(a["exit_to_entry_energy"],1)
        self.assertGreater(b["exit_to_entry_energy"],1)
        self.assertLess(a["exact_outer_station_echo_delta"],0.)
        self.assertGreater(b["exact_outer_station_echo_delta"],0.)
        self.assertLess(a["exit_geo_energy_at_cap"],a["uniform_weak_drive_exit_cap"])
        prior=receiver_benchmark(steps=1200)["finite_receiver"]["exact_source_comparator_change"]
        self.assertAlmostEqual(a["exact_outer_station_echo_delta"],prior,places=9)

    def test_arrival_jacobian_is_inverse_energy_gain_in_same_exterior(self):
        q=evolve(steps=720)
        early=evolve(launch=-.02,steps=720)["external_arrival_v"]
        late=evolve(launch=.02,steps=720)["external_arrival_v"]
        self.assertAlmostEqual((late-early)/.04,1/q["exit_to_entry_energy"],places=9)

    def test_energy_duration_and_signal_code_comparison(self):
        on_off=decoder_bound(.01,.01,.81)
        antipodal=decoder_bound(.01,.01,.81,True)
        self.assertEqual(on_off/antipodal,4.)
        self.assertAlmostEqual(on_off,math.pi*(-math.log(.0396))*.9/.01,places=10)
        a,energy=compact_example(256)
        self.assertGreater(a,math.pi)
        self.assertAlmostEqual(energy,math.pi**2/2,places=7)
        with self.assertRaises(ValueError):
            decoder_bound(.5,.01,.81)
        self.assertLess(weak_drive_cap(1e-9,5,5,.01,.02),1e-10)


if __name__=="__main__":
    unittest.main()

