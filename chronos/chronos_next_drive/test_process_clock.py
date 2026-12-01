import math
import unittest

import numpy as np

from process_clock import (I0, ORDERS, PROFILES, STATES, audit, composition_masses,
                           delayed, delayed_block, fixed, generator, read_probability,
                           selection_bound, simultaneous, spectrum, sweep, unequal_schedule)


class TestProcessClock(unittest.TestCase):
    def test_unique_constraints_do_not_select_the_update_rule(self):
        runs = audit()
        self.assertEqual(runs["synchronous_fail"],[("I",)*3,("N",)*3])
        self.assertEqual(len(runs["sweep_fail"]),6)
        self.assertEqual(sum(runs["successful_permutations_per_pair"].values()),512)
        for p in PROFILES:
            for x in STATES:
                order = next(o for o in ORDERS if sweep(p,x,o)==fixed(p))
                ticks = list(zip((3.,6.,9.),order))
                links = ((0.,.6,1.5),(1.3,0.,.4),(.8,1.7,0.))
                self.assertEqual(delayed(p,x,ticks,links)[-1][2],fixed(p))
        self.assertEqual(fixed(("I",)*3),I0)
        self.assertEqual(simultaneous(("I",)*3,(1,0,0)),(0,1,0))

    def test_open_positive_delay_cycle(self):
        ticks = unequal_schedule()
        p = ("I",)*3
        expected = [(0,1,0),(0,1,1),(0,0,1),(1,0,1),(1,0,1),(1,0,1),(1,0,0),(1,1,0),(0,1,0)]
        for d in (.01,.4,1.999):
            delays = tuple(tuple(0 if j==i else d for j in range(3)) for i in range(3))
            states = [x for _,_,x in delayed(p,(0,1,0),ticks,delays)]
            self.assertEqual(states,expected*2)
            periodic = sum(delayed(p,x,ticks[:9],delays)[-1][2]!=(0,0,0) for x in STATES)
            self.assertEqual(periodic,4)

    def test_random_clock_rates_and_generator(self):
        sharp = (3-math.sqrt(5))/2
        for p in (("I",)*3,("N",)*3):
            self.assertAlmostEqual(spectrum(p,(1.,1.,1.))[0],sharp,places=13)
            self.assertAlmostEqual(np.max(spectrum(p,(1.,1.,1.))[1]),10/3,places=13)
        for rates in ((.1,.2,3.),(1.,.3,.1),(1.,1.,10.)):
            for p in PROFILES:
                np.testing.assert_allclose(generator(p,rates).sum(axis=1),0,atol=3e-15)
                self.assertGreaterEqual(spectrum(p,rates)[0],sharp*min(rates)-1e-12)
        dt,p = delayed_block((1.,1.,1.),.25)
        self.assertEqual(dt,2.)
        self.assertAlmostEqual(p,math.exp(-6)/27)
        d_fast,p_fast = delayed_block((7.,7.,7.),.25/7)
        self.assertAlmostEqual(7*d_fast,dt)
        self.assertAlmostEqual(p_fast,p)

    def test_operational_and_selection_controls(self):
        for t in (-1.,0.,.25):
            self.assertEqual(read_probability(t,1,1.,.25),0.)
        self.assertAlmostEqual(read_probability(1.25,1,1.,.25),1-math.exp(-1))
        self.assertEqual(selection_bound(1,1),0.)
        self.assertAlmostEqual(selection_bound(.75,.75),1/3)
        self.assertAlmostEqual(selection_bound(.8,.6,.02),.525)
        self.assertEqual(composition_masses(np.eye(2)),(0.,2.))
        np.testing.assert_allclose(composition_masses(np.array([[.8,.3],[.2,.7]])),(.5,1.5))
