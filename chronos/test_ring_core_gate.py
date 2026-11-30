import math
import unittest

from ring_core_gate import Core, Jet, LINE_FACTOR, boundary_fluxes, null_ricci, support_gate, verify, ring_tube_bound, ring_normal_flux_quadrature

class CylindricalSourceTests(unittest.TestCase):
    def test_flat_control(self):
        p=verify(Core(1,0,0),64)
        self.assertEqual(p["radial_weighted"],0)
        self.assertEqual(p["angular_weighted"],0)
        self.assertFalse(p["boundary"]["both_nec_forbidden"])

    def test_conical_excess_and_deficit(self):
        for beta in (.3,.7,1,1.2,2,3):
            p=verify(Core(beta,0,0),512)
            self.assertEqual(p["boundary"]["both_nec_forbidden"],beta>1)
            self.assertAlmostEqual(p["radial_weighted"],1-beta,places=9)
            self.assertAlmostEqual(p["angular_weighted"],1-beta,places=9)

    def test_axis_and_join_limits(self):
        model=Core(2,.3,-.2,2)
        a,b,f=model.sample(0)
        self.assertEqual((f.value,f.d1,a.d1,b.d1),(0,1,0,0))
        self.assertAlmostEqual(math.prod(boundary_fluxes(a,b,f)),1)
        a,b,f=model.sample(2)
        self.assertEqual((f.d1,f.d2,a.value,a.d1,b.value,b.d1),(2,0,0,0,0,0))

    def test_independent_ricci_quadrature_refines(self):
        for model in (Core(2,.2,-.05),Core(2,.6,.6),Core(.7,2,-.3)):
            low=max(verify(model,32)["identity_abs_error"])
            result=verify(model,256)
            high=max(result["identity_abs_error"])
            self.assertLess(high,low/1000)
            self.assertLess(high,1e-7)
            self.assertGreater(result["radial_warp_penalty"],0)

    def test_high_core_blueshift_fails_radial_even_when_angular_integral_positive(self):
        d=verify(Core(2,.6,.6),256)
        self.assertGreater(d["angular_weighted"],0)
        self.assertLess(d["radial_weighted"],-1)
        self.assertTrue(d["boundary"]["both_nec_forbidden"])

    def test_margin_accounts_for_nonzero_edge_gradients(self):
        # Positive product, even when one factor is less than unity.
        x,y=boundary_fluxes(Jet(0,1.2,0),Jet(0,.2,0),Jet(1,2,0))
        self.assertAlmostEqual(x*y,1.76)
        self.assertTrue(support_gate(x,y)["both_nec_forbidden"])
        self.assertFalse(support_gate(-2,-2)["both_nec_forbidden"])
        self.assertFalse(support_gate(.5,2)["both_nec_forbidden"])

    def test_constant_clock_renormalization(self):
        a,b,f=Jet(0,.4,1),Jet(0,.2,.1),Jet(1.6,1.9,.4)
        aa,bb=Jet(2,a.d1,a.d2),Jet(-.5,b.d1,b.d2)
        self.assertEqual(null_ricci(a,b,f),null_ricci(aa,bb,f))
        self.assertAlmostEqual(math.prod(boundary_fluxes(a,b,f)),
                               math.prod(boundary_fluxes(aa,bb,f)))
        self.assertGreater(LINE_FACTOR,3e43)

    def test_core_size_does_not_dilute_integrated_requirement(self):
        p=verify(Core(2,.2,-.05,.01),256)
        q=verify(Core(2,.2,-.05,10),256)
        for d in ("radial_weighted","angular_weighted","radial_warp_penalty"):
            self.assertAlmostEqual(p[d],q[d],places=12)

    def test_deficit_is_not_matter_certificate(self):
        q=verify(Core(.7,2,-.3),256)
        self.assertFalse(q["boundary"]["both_nec_forbidden"])
        self.assertLess(min(q["radial_weighted"],q["angular_weighted"]),0)

    def test_invalid_domain(self):
        for beta,r in [(0,1),(1,-1),(float("nan"),1)]:
            with self.assertRaises(ValueError):
                Core(beta,0,0,r)
        with self.assertRaises(ValueError):
            verify(Core(2,0,0),5)


    def test_finite_ring_gauss_bonnet_boundary(self):
        t=ring_tube_bound(.1)
        self.assertTrue(t["nonnegative_density_excluded"])
        self.assertAlmostEqual(t["kg_integral"],4*math.pi)
        self.assertLess(t["integrated_density_upper_J_per_m"],-2.9e43)
        for q in (.05,.3,.5,.73,.8,.9):
            row=ring_tube_bound(q)
            self.assertAlmostEqual(row["normal_log_axial_scale_flux"],ring_normal_flux_quadrature(q,256),places=9)
            self.assertEqual(row["nonnegative_density_excluded"],q<math.sqrt(5)/3)

    def test_finite_ring_robust_margin_not_a_pass_on_other_side(self):
        zero=ring_tube_bound(.25)
        self.assertFalse(ring_tube_bound(.25,-zero["integrated_density_upper"]+1e-6)["nonnegative_density_excluded"])
        self.assertTrue(ring_tube_bound(.25,.1)["nonnegative_density_excluded"])
        with self.assertRaises(ValueError):
            ring_tube_bound(1.0)

