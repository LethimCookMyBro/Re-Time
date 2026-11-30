import unittest

from fgm_scalar_ports import PERIOD, solve


class ScalarPortTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result=solve(.2)

    def test_equal_work_and_closed_port_reaction(self):
        d=self.result
        w=d["killing_work"]
        self.assertGreater(d["earliest_cross_port_stencil_time_lower_bound"],PERIOD)
        self.assertGreater(w["even"],0.)
        self.assertAlmostEqual(w["even"],w["odd"],delta=1e-16)
        self.assertAlmostEqual(w["even"],2*w["reference"],delta=1e-16)
        self.assertLess(max(d["relative_energy_work_error"].values()),1e-12)
        self.assertLess(d["stability_bound"],2.)
        self.assertGreater(d["after_drive_port_force_proxy"]["odd"],0.)

    def test_null_direction_is_dark_not_empty(self):
        d=self.result
        i=d["affine_null_integral"]
        self.assertGreater(i["reference"],0.)
        self.assertEqual(i["even"],4*i["reference"])
        self.assertEqual(i["odd"],0.)
        self.assertGreater(d["local_energy_gate"]["odd"],0.)
        self.assertGreater(d["local_energy_gate"]["even"],0.)
        self.assertEqual(max(d["local_energy_before_t1p5"].values()),0.)
        self.assertGreater(d["ray_arrival_t"],d["ray_start_t"])

    def test_reflection_vs_direct_and_padding(self):
        a,b,c=self.result,solve(.2,reflected=False),solve(.2,pad=1.6)
        for key in ("killing_work","affine_null_integral","local_energy_gate"):
            for mode in a[key]:
                self.assertAlmostEqual(a[key][mode],b[key][mode],delta=1e-16)
                self.assertAlmostEqual(a[key][mode],c[key][mode],delta=1e-16)

    def test_zero_input_and_analytic_chiral_limit(self):
        a=solve(.4,amplitude=0.)
        for k in ("killing_work","affine_null_integral","local_energy_gate"):
            self.assertEqual(set(a[k].values()),{0.})
        # Flat head-on waves f(t-x) ± g(t+x): same T_uu, oblique contrast.
        f,g=.3,.3
        def stress(s):
            t,x=f+s*g,-f+s*g
            return (t*t+x*x)/2,(t+x)**2,t*t
        e,o=stress(+1),stress(-1)
        self.assertEqual(e[0],o[0])
        self.assertEqual(e[1],o[1])
        self.assertGreater(e[2],0.)
        self.assertEqual(o[2],0.)


if __name__ == "__main__":
    unittest.main()
