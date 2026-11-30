import unittest
import numpy as np

from mmp_quantum_pump import CENTER, Experiment, ladders, square


class QuantumPumpTest(unittest.TestCase):
    def test_project_after_squaring(self):
        q,p = ladders(2.,5)
        self.assertAlmostEqual(square([q],5)[-1,-1],2.25)
        self.assertAlmostEqual(square([p],5)[-1,-1],9.)
        self.assertNotAlmostEqual((q[:5,:5]@q[:5,:5])[-1,-1],2.25)

    def test_stationary_smeared_noise(self):
        e = Experiment(1,1,8,10).build()
        d = e.quantum(0,600)
        t = e.times(0,600,CENTER)
        freq = e.weights(t,CENTER)@np.exp(1j*t[:,None]*e.energy)
        v = np.array([o[1:,0]*freq[1:] for o in e.obs])
        exact = (v.conj()@v.T).real
        np.testing.assert_allclose(d["covariance"],exact,rtol=0,atol=2e-10)
        self.assertGreater(abs(exact[0,1]),1e-6)
        self.assertLess(abs(d["total"]),1e-11)
        self.assertLess(d["norm_error"],1e-10)

    def test_independent_weak_slope_and_work(self):
        e = Experiment(1,1,8,12).build()
        hi,lo = [e.quantum(a,800) for a in (.02,-.02)]
        slope = (np.array(hi["mean"])-lo["mean"])/.04
        # Independent spectral oracle and direct eigensystem evolution.
        np.testing.assert_allclose(slope,[-1.10536169166e-5,-1.94937018398e-8],
                                   rtol=0,atol=2e-12)
        self.assertAlmostEqual(hi["final_static_excitation"],5.12941766515829e-9,places=14)
        self.assertLess(hi["work_error"],5e-13)

    def test_decoupled_harmonic_control(self):
        e = Experiment(1,1,6,12,coupling=0.,quartic=0.).build()
        q,c = e.quantum(20,800), e.classical(20,800)
        np.testing.assert_allclose(q["mean"],c["mean"],rtol=0,atol=1e-10)
        self.assertLess(abs(q["covariance"][0][1]),1e-10)
        self.assertGreater(q["total"],0.)

    def test_matched_negative_gate_and_distinguishability(self):
        e = Experiment(4,2,2,5).build()
        q,r,c = e.quantum(-2,320),e.quantum(0,320),e.classical(-2,320)
        self.assertLess(q["total"],-8e-5)
        self.assertLess(c["total"],0.)
        self.assertLess(abs(q["total"]-c["total"]),2e-5)
        p,ratio = q["excited_probability"],q["final_static_excitation"]/q["gap"]
        self.assertLessEqual(p,ratio)
        self.assertLess(abs(q["total"])/(q["total_sd"]+r["total_sd"]),np.sqrt(ratio/(1-ratio)))
        self.assertGreater(q["early_change"],abs(q["total"]))  # no physical arrival test

    def test_reject_pre_pulse_detector_and_excessive_basis(self):
        e = Experiment()
        with self.assertRaises(ValueError):
            e.quantum(0,center=1.)
        with self.assertRaises(ValueError):
            Experiment(20,2,8,8).build()


if __name__ == "__main__":
    unittest.main()
