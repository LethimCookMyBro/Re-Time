import unittest
from fractions import Fraction as F

from ellis_kg import cleared_residual, lowest_dirichlet, regular_series


class EllisTests(unittest.TestCase):
    def test_published_branch_fails_exact_substitution(self):
        self.assertEqual(cleared_residual([F(1), F(-2)],F(1),F(0)), (F(0), F(0), F(-2)))
        r=regular_series(F(1),F(0),12)
        self.assertEqual(r[:4], [F(1), F(-2), F(0), F(-4,15)])
        self.assertTrue(all(x==0 for x in cleared_residual(r,F(1),F(0))[:11]))

    def test_top_coefficient_exact_for_degrees(self):
        for n in range(1,12):
            c=[F(2)]*n+[F(3,7)]
            self.assertEqual(cleared_residual(c,F(1),F(1,2))[-1],F(3,14))

    def test_elliptic_ground_spectrum_is_positive(self):
        for mu,ell in ((0.,0),(1.,0),(1.,1)):
            coarse=lowest_dirichlet(halfwidth=20,cells=200,b=1.,mu=mu,ell=ell)
            fine=lowest_dirichlet(halfwidth=20,cells=400,b=1.,mu=mu,ell=ell)
            finest=lowest_dirichlet(halfwidth=20,cells=800,b=1.,mu=mu,ell=ell)
            self.assertGreater(finest,mu*mu)
            self.assertLess(abs(fine-finest),abs(coarse-fine))
            larger=lowest_dirichlet(halfwidth=40,cells=1600,b=1.,mu=mu,ell=ell)
            self.assertGreater(larger,mu*mu)
            self.assertLess(larger,finest)


if __name__ == "__main__":
    unittest.main()
