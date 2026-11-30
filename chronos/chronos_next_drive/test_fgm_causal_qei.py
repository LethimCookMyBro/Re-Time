import math
import unittest

from fgm_causal_qei import budget, window
from fgm_precursor_gate import source
from fkz_finite_core import quad


class CausalQEITests(unittest.TestCase):
    def test_sampler_and_exact_gradient_cost(self):
        a, b, p = 2., 7., .4
        s, d = window(a,b,p)
        start = a+p*(b-a)
        self.assertEqual([s(x) for x in (-1,0,1,a,start,b,b+1)], [0,0,.5,1,1,0,0])
        self.assertGreater(s(start+.5),s(start+1))
        k=math.pi/(2*(b-start))
        self.assertAlmostEqual(d,a/a**2+quad(lambda x:(k*math.sin(k*(x-start)))**2,start,b))
        with self.assertRaises(ValueError):
            window(0,b,p)

    def test_same_source_affine_normalization_and_convergence(self):
        d=source(3200)
        a=budget(d)
        b=budget(source(1600))
        k="necessary_Gc_over_M2_for_no_positive_prefix_at_zero_baseline"
        self.assertAlmostEqual(a["unweighted_positive_geometric_leak_over_M"],d["weighted_flux"],delta=1.e-9)
        self.assertAlmostEqual(a[k],b[k],places=7)
        self.assertAlmostEqual(a[k],12*math.pi*a["weighted_geometric_positive_leak_over_M"]/
                               a["sampler_derivative_norm_times_M"])
        self.assertGreater(a["necessary_over_nominal"],1e6)
        self.assertAlmostEqual(a["max_prefix_lower_bound_over_M_at_zero_baseline"],
                               a["weighted_geometric_positive_leak_over_M"]*(1-1/a["necessary_over_nominal"]))
        self.assertGreater(a["sufficient_Gc_over_M2_for_local_pointwise_affine_vacuum_compensation"],a[k])

    def test_zero_source_and_large_reference_budget(self):
        z=budget(source(800,0.))
        self.assertEqual(z["necessary_over_nominal"],0.)
        self.assertEqual(z["minimum_positive_baseline_weighted_geometric_flux_over_M"],0.)
        self.assertEqual(budget(source(800),10.)["minimum_positive_baseline_weighted_geometric_flux_over_M"],0.)
        with self.assertRaises(ValueError):
            budget({},float("nan"))


if __name__ == "__main__":
    unittest.main()
