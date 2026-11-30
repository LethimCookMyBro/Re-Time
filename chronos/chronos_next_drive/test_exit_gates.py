from __future__ import annotations

import math
import unittest

from fermi_null import (OMEGA, PUBLISHED, WIDE, all_azimuths_bound, collector, kinematics,
                        plane, scalar_mode_bracket, shot, variant_planar_bound)
from ori_collar import dec_expansion_rate_upper, exact_flight_budget, leaf_budget, tube_gate
from ori_ltb import quadrature


class OriCollarTests(unittest.TestCase):
    def test_no_overlap_and_strict_compactness(self):
        for x in (.001,.5,1.,2.,12.):
            for d in (1.00001,1.25,2.):
                y=tube_gate(x,d)
                self.assertLess(y["density_fraction_strictly_below_for_untrapped_round_sphere"],
                                y["density_fraction_strictly_above_for_matching"])
                self.assertGreater(y["enclosing_compactness_strictly_above"],1.)
        self.assertAlmostEqual(tube_gate(.001,1.25)["enclosing_compactness_strictly_above"],
                               (2.25/2)**2,places=5)

    def test_dec_and_variance_gate(self):
        h,a,b=.3,.5,.07
        exact=.75*(4*h*h-(a+b)**2)-.25*(a-b)**2
        self.assertAlmostEqual(dec_expansion_rate_upper(a,b,h,h,h),exact)
        self.assertLess(dec_expansion_rate_upper(.53,.18,.02,.51,.20),0.)
        v=.04
        self.assertAlmostEqual(leaf_budget(h,a+b,v,((a-b)**2+v)/2,-6*h*h),exact)
        e=.1
        self.assertAlmostEqual(leaf_budget(h,2*h,2*e*e,0.,-6*h*h+e*e/2),e*e/4)

    def test_open_annulus_against_quadrature(self):
        x,w=quadrature(48)
        alpha,chi=.1,1.4
        amin=alpha/(1-alpha)*math.sinh(chi)**2
        a=amin+(1-amin)*x
        numeric=(1-amin)*sum(w*math.sqrt(1-alpha)/(a*(alpha/a+1-alpha)**.5))
        d=exact_flight_budget(alpha,.4,chi)
        self.assertAlmostEqual(d["available_conformal_time_to_outer_horizon"],numeric,places=12)
        self.assertLess(exact_flight_budget(.2,.5,1.5)["initial_signal_headroom"],0.)


class FermiNullTests(unittest.TestCase):
    def test_planar_center_and_interval_bounds(self):
        dt,phi,s=plane(OMEGA,128)
        self.assertAlmostEqual(dt,-8.17214130862,places=9)
        self.assertAlmostEqual(plane(OMEGA,256)[1],phi,places=7)
        self.assertGreater(s,900.)
        self.assertLess(all_azimuths_bound(.0090018),0.)
        b=variant_planar_bound()
        self.assertLess(b["ring_record_time_upper_over_Rc"],-3.7)
        for omega in (.18495,.185,.18505):
            self.assertLess(plane(omega,metric=WIDE)[0],b["exit_time_upper_over_Rc"])

    def test_hamiltonian_gradient(self):
        for r,z in ((1.71,.05),(.279,-.05),(1.4,0.),(2.,.1)):
            f,dr,dz,*_,energy=kinematics(r,z,.185,WIDE)
            h=1e-6
            self.assertGreater(f,0.)
            self.assertGreater(energy,0.)
            for grad,(xr,xz) in zip((dr,dz),((h,0.),(0.,h))):
                actual=(kinematics(r+xr,z+xz,.185,WIDE)[0]-
                        kinematics(r-xr,z-xz,.185,WIDE)[0])/(2*h)
                self.assertAlmostEqual(grad,actual,places=6)

    def test_integrator_agreement_and_finite_perturbation(self):
        t,ph,_=plane(.185,metric=WIDE)
        c=shot(.185,0.,1e-13,WIDE)
        self.assertAlmostEqual(c["t"],t,places=6)
        self.assertAlmostEqual(c["phi"],math.remainder(ph,math.tau),places=5)
        for beta,z0 in ((.01,.005),(.01,-.005),(-.01,.005)):
            d=shot(.18505,beta,1e-12,WIDE,z0)
            self.assertGreater(d["outgoing_pr"],0.)
            self.assertLess(d["null_constraint_abs_max"],1e-7)
            self.assertLess(collector(d,.453,.228,.035,.02)["t_record_over_Rc"],-10.)
        self.assertEqual(collector({"phi":2.,"z":0.})["state"],"MISSED_PATCH")

    def test_invalid_parameters(self):
        with self.assertRaises(ValueError):
            shot(.009,0.)
        with self.assertRaises(ValueError):
            all_azimuths_bound(.012)
        with self.assertRaises(ValueError):
            tube_gate(1.,1.)

    def test_scalar_bracket_core_and_weighted_trial(self):
        x,w=quadrature(32)
        norm=sum(w*x*(1-x*x)**2)
        deriv=sum(w*4*x**3)/.6**2
        self.assertAlmostEqual(deriv/norm,6/.6**2,places=11)
        for metric in (PUBLISHED,WIDE):
            b=scalar_mode_bracket(metric)
            self.assertGreater(b["hardy_lower_kappa_R"],0.)
            self.assertLess(b["hardy_lower_kappa_R"],b["core_trial_upper_kappa_R"])
            self.assertAlmostEqual(b["core_trial_upper_kappa_R"]**2/metric[1]**2,deriv/norm)
            self.assertLess(b["trial_rayleigh_R_squared_at_one_pct_above_upper"],0.)


if __name__=="__main__":
    unittest.main()

