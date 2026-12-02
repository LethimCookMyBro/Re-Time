import unittest

import numpy as np

from late_scalar_stress import angular_logs, center_compact, diagonal_trace, first_order_bias, readout, wick2


class TestLateScalarStress(unittest.TestCase):
    def test_keep_joint_pole_contact(self):
        for shift in (-.3,.05,.55):
            a,c=1.1,.7
            p,q,common=angular_logs(a,c,shift)
            direct=np.log(abs((2-p)/p))-np.log(abs((2-q)/q))
            self.assertAlmostEqual(common,direct,places=13)
        self.assertAlmostEqual(angular_logs(a,c,0.)[2],2*np.log1p(a/c))

    def test_regulator_order_is_observable(self):
        bad,right=first_order_bias(2.,.35,56)
        self.assertAlmostEqual(bad,-.00104513317563,places=10)
        self.assertLess(abs(right),2e-10)

    def test_center_mixed_time_without_finite_difference(self):
        self.assertAlmostEqual(center_compact(2.,72),1.11980836e-5,places=11)
        self.assertAlmostEqual(center_compact(2.,72,mixed_time=True),3.16522095e-5,places=11)
        self.assertLess(center_compact(4.,52),0.)

    def test_offcenter_translated_trace(self):
        wick,trace,tt=diagonal_trace(2.,.35,(17,12,17,16))
        self.assertAlmostEqual(wick,1.31704e-5,delta=1.1e-9)
        self.assertAlmostEqual(trace,3.8662e-5,delta=2.2e-8)
        self.assertAlmostEqual(tt,.000194762,delta=5e-7)

    def test_late_support_and_trace_constraint(self):
        with self.assertRaises(ValueError):
            wick2(1.4,.35,.04,0.,(4,4,4,4))
        with self.assertRaises(ValueError):
            diagonal_trace(1.35,.35,(4,4,4,4))
        for wtt,wrr,lap in ((3.,1.5,2.),(2.,.3,.7)):
            tensor,trace,_=readout(wtt,wrr,lap,.1,.3,.5,.1)
            self.assertAlmostEqual(trace,-tensor[0]+tensor[2]+2*tensor[3])
