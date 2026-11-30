import math
import unittest

from fgm_state_junction import (diagnostic, incident, neutral_row, qei_control,
                                run, stencil_schwarzian, tangent_slope)
from transparent_vaidya import ETA, OFF, equilibrium, evolve


class SameStateJunctionTests(unittest.TestCase):
    def test_prepared_state_derivative_and_positive_integrated_energy(self):
        profile = incident(.01)
        self.assertEqual(profile(0.),(1.,0.))
        self.assertAlmostEqual(profile(OFF)[0]-1.,.000128345057145,places=14)
        self.assertEqual(profile(OFF+1),profile(OFF))
        for v in (8.01,10.,13.,16.,17.99):
            e = .0001
            self.assertAlmostEqual((profile(v+e)[0]-profile(v-e)[0])/(2*e),profile(v)[1],places=10)
        with self.assertRaises(ValueError):
            incident(.01,amp=.5)
        with self.assertRaises(ValueError):
            evolve(profile=lambda _: (1.1,0.))

    def test_analytic_map_matches_clock_stencil_including_pulse_edge(self):
        h = .01
        p = incident(h)
        d = evolve(0.,1200,profile=p)
        for v in (0.,10.,13.,16.,18.,18.1,25.):
            s = d['invert'](v,2)
            y = d['at'](s)
            z = diagnostic(y,d,p,h)
            self.assertAlmostEqual(z['schwarzian'],stencil_schwarzian(s,y,d),delta=2e-9)
            self.assertAlmostEqual(z['classical_b'],z['q_prime']**2*z['incident'],places=15)
        self.assertEqual(z['classical_b'],0.)
        self.assertGreater(abs(z['same_state_b']),5e-8)

    def test_zero_drive_still_has_bulk_trace(self):
        h = .01
        p = incident(h,amp=0.)
        d = evolve(0.,400,profile=p)
        row = diagnostic(d['at'](12.),d,p,h)
        self.assertAlmostEqual(row['schwarzian'],0.,places=13)
        self.assertAlmostEqual(row['q_prime'],1.,places=13)
        self.assertLess(row['lifted_trace_a'],-.008)
        self.assertAlmostEqual(row['lifted_trace_a'],row['lifted_trace_b'],places=12)

    def test_neutral_static_curve_cannot_reset_after_the_quantum_pulse(self):
        p = incident(.01)
        for v in (10.,14.,18.,25.):
            row = neutral_row(p,v)
            self.assertAlmostEqual(row['q_prime'],1.,places=12)
            self.assertAlmostEqual(row['pressure_residual'],0.,places=12)
        self.assertGreater(abs(row['fixed_eos_residual']),1e-5)
        self.assertLess(row['w'],0.)
        self.assertGreater(equilibrium(eta=ETA)[2],0.)
        self.assertAlmostEqual(equilibrium(eta=tangent_slope())[2],0.,places=13)

    def test_scaling_and_regular_classical_return(self):
        out = run(1200)
        stable,critical = out['cases'][2:4],out['cases'][-2:]
        self.assertTrue(all(c['regular'] and c['min_f']>0 for c in out['cases']))
        for rows,ratio in ((stable,100.),(critical,1000.)):
            a,b = (r['max_abs_b_residual'] for r in rows)
            self.assertAlmostEqual(a/(b*ratio),1.,delta=.02)
        self.assertLess(stable[-1]['max_abs_linear_error'],1e-12)
        self.assertTrue(all(r['elapsed_station_proper']>0 for r in out['classical_only_echoes']))

    def test_compact_qei_geometric_witness_converges_to_analytic_control(self):
        z = qei_control(256.)
        self.assertLess(z['residual'],0.)
        self.assertAlmostEqual(z['residual'],-15*math.pi/64,delta=2e-6)
        self.assertAlmostEqual(z['ibp_error'],0.,places=10)
        self.assertAlmostEqual(z['square_error'],0.,places=10)
        with self.assertRaises(ValueError):
            qei_control(2.)
