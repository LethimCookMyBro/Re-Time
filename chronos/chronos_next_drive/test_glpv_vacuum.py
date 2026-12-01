import unittest
from decimal import Decimal as D, localcontext

from glpv_vacuum import audit, tail, tensor_coefficients


class GlpvVacuumTest(unittest.TestCase):
    def test_analytic_reconstruction_background_and_neutral_first_derivative(self):
        with localcontext() as ctx:
            ctx.prec=80
            for x in (3,8,32,60):
                b=tail(x)
                a0,a1,a2,c,e=b["coeff"]
                F,H=tensor_coefficients(b["coeff"],D(1))
                self.assertLess(abs(F-b["F"]),D("1e-76"))
                self.assertLess(abs(H-1),D("1e-76"))
                self.assertLess(abs(-a1-6*a2+8*c+12*e),D("1e-76"))
                self.assertGreater(b["delta"],0)
                midpoint=(tail(D(x)+D("1e-6"))["J"]-tail(D(x)-D("1e-6"))["J"])/D(".0002")
                q=b["q"]
                self.assertLess(abs(midpoint-(1-q*q)/(1+q+q*q)),D("1e-13"))

    def test_on_branch_tensor_weights_from_reported_constraints_not_printed_asymptote(self):
        expected=[-13/8,9/4,-5/8,15/8,-11/8]
        actual=audit(60)["coeff_over_q"]
        for a,b in zip(actual,expected):
            self.assertAlmostEqual(a,b,places=13)

    def test_same_limiting_metric_and_distinct_odd_tensor_symbols(self):
        a,b=audit(32),audit(60)
        for key,value in (("background",1.),("positive_limit",1-11/64),("negative_limit",-3/8)):
            r=b["paths"][key]
            self.assertAlmostEqual(r["twoG4"],1.,places=7)
            self.assertAlmostEqual(r["H"],value,places=7)
            self.assertLess(abs(r["Xcan"]),abs(a["paths"][key]["Xcan"]))
        self.assertLess(b["paths"]["negative_limit"]["radial_c2"],0.)

    def test_physical_scalar_schur_scale_for_multiple_harmonics(self):
        for ell in (2,8,256):
            b=audit(60,ell=ell)["ratios"]
            self.assertAlmostEqual(b["K_time"],1.,places=13)
            self.assertAlmostEqual(b["Z"],59/60,places=13)
            self.assertAlmostEqual(b["F4_can"],(60/59)**2,places=13)

    def test_geometric_support_cannot_be_quadratic_in_published_tail(self):
        b=audit(60)["ratios"]
        self.assertAlmostEqual(b["Gtt"],-10+5/60,places=12)
        v=tail(32)
        w=tail(60)
        self.assertGreater(abs(w["Gtt"]/w["q"]**4),abs(v["Gtt"]/v["q"]**4))

    def test_domain(self):
        for x,tau,ell in ((0,100,8),(71,100,8),(5,0,8),(5,100,1)):
            with self.assertRaises(ValueError):
                tail(x,tau,ell)


if __name__=="__main__":
    unittest.main()
