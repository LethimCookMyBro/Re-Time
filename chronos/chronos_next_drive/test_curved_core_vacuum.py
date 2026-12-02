import math
import unittest

import numpy as np

from curved_core_vacuum import D, H, L, N0, budget, core, lapse, load, rn_cap, rn_load, solve, tail


class CurvedCoreVacuum(unittest.TestCase):
    def test_fixed_optical_end(self):
        x=np.linspace(0,8,257)
        v=lapse(x)
        self.assertTrue(np.all(np.diff(v)>=0))
        np.testing.assert_array_equal(v[x>=6],1.)
        np.testing.assert_allclose(v[x<=L],N0/np.cos(x[x<=L]/H))
        np.testing.assert_allclose(lapse(-x),v)

    def test_common_core_wronskian_and_free_solution(self):
        w=np.array([0.,.05,.25])
        c,s,cp,e=core(np.array([[0],[2]]),w,48,False)
        np.testing.assert_allclose(c*e-s*cp,1,atol=1e-13)
        np.testing.assert_allclose(e[0],np.cosh(w*L))
        self.assertAlmostEqual(s[0,0],L)

    def test_pole_boundary_selects_fast_extension(self):
        w=np.array([0.,.2,.6]); a=np.array([[0],[2],[6]])
        h=load(a,w,240,40,True)
        mat=[core(a,w,80,up) for up in (False,True)]
        ref=np.empty((3,3))
        ref[0]=[1/D]+list(w[1:]/np.tanh(D*w[1:]))
        for l in (1,2): ref[l]=(w*w+(l/H)**2)/ref[l-1]
        for i,sign in enumerate([-1,1]):
            c,s,cp,e=mat[i]; center=(cp+c*h[i])/(e+s*h[i])
            self.assertTrue(np.all(sign*(center-ref)>=-2e-12))

    def test_finite_bounds_include_independent_control(self):
        ref=dict(null=-.00411534555343,rho=-.003169204367,pr=-.000946141187,pt=.004744408702)
        coarse=solve(160,120)['stress']; fine=solve(320,240)['stress']
        for n,k in ref.items():
            u,v=fine[n]['interval']
            self.assertLess(u,k); self.assertLess(k,v)
            self.assertLess(v-u,np.ptp(coarse[n]['interval']))
        self.assertLess(fine['null']['interval'][1],0)
        self.assertLess(tail(18,4.)[0],5e-8)

    def test_canonical_tail_comparison_and_geometry(self):
        end=3.; s=np.linspace(0,2.99,300)
        r,b=rn_cap(s)
        self.assertTrue(np.all(b+1e-15>=N0/np.sin((D-L-s)/H)))
        self.assertTrue(np.all(np.diff(b)>=0) and np.all(np.diff(r)>=0))
        np.testing.assert_allclose((b/r)[s>=1.5],(1-1/r)[s>=1.5])
        w=np.array([0.,.05,.5]); a=np.array([[0],[2],[6]])
        h=rn_load(a,w,480)[0]
        self.assertEqual(h[0,0],1/end)
        ref=load(a,w,480,40,True)[1]
        self.assertTrue(np.all(h>ref))

    def test_budget_is_not_a_self_sourcing_solution(self):
        q=budget()
        self.assertGreater(q['core_flare_budget_lower_per_epsilon'],0)
        self.assertLess(q['core_flare_budget_lower_per_epsilon'],.03)
        self.assertGreater(q['scaled_cap_transverse_curvature_excess_floor'],.10)
        self.assertAlmostEqual(q['product_horn_transverse_excess_floor'],1.13737903689,places=8)
        s=solve(160,120,end=3.)['stress']['null']
        self.assertLess(s['interval'][1],-q['s_wave_center_negative_bound'])
        lo,hi=q['cap_negative_mean_required_times_Ga2']
        self.assertLess(lo,.02367);self.assertGreater(hi,.02367)

    def test_rejected_domains(self):
        for s,end in [(-1,3),(3,3),(1,3.9),(1,float('nan')),(float('nan'),3)]:
            with self.assertRaises(ValueError): rn_cap(s,end)
        for args in [dict(cells=5),dict(panels=3),dict(last=0),dict(Z=math.nan)]:
            with self.assertRaises(ValueError): solve(**args)
