"""Fixed-gate experiments. Run with PYTHONPATH=chronos/chronos_next_drive."""
from pathlib import Path
import json
import numpy as np
from mmp_quantum_pump import CENTER, EARLY, Experiment, PULSE_END, WT


def infer(q, baseline):
    ratio = q["final_static_excitation"]/q["gap"]
    p = q["excited_probability"]
    assert 0 <= p <= ratio + 1e-13
    signal = abs(q["total"])/(q["total_sd"]+baseline["total_sd"])
    cs = np.sqrt(p/(1-p))
    assert signal <= cs + 1e-12
    return dict(sigma_normalized_contrast=signal, fidelity_contrast_ceiling=float(cs),
                spectral_excitations_ceiling=ratio,
                max_success_equal_prior_from_gap=min(1.,(1+np.sqrt(ratio))/2),
                exact_max_success_equal_prior=(1+np.sqrt(p))/2)


def compare(ma,mx,da,dx,steps,amps):
    e = Experiment(ma,mx,da,dx).build()
    baseline = e.quantum(0,steps)
    rows = []
    for a in amps:
        q,c = e.quantum(a,steps),e.classical(a,steps)
        bound = infer(q,baseline)
        rows.append(dict(amplitude=a,quantum=q,classical=c,bounds=bound))
        print(f"{ma}/{mx} caps={da}/{dx} steps={steps}, A={a:g}: "
              f"Q={q['total']:+.11g}, C={c['total']:+.11g}, Qbare={q['bare_vacuum_subtracted_total']:+.9g}, "
              f"RMS={q['total_sd']:.9g}, Cov={q['covariance'][0][1]:+.9g}, W={q['work']:.9g}, "
              f"early={q['early_change']:.6g}, N_X={q['peak_free_pump_number']:.6g}, "
              f"p_exc={q['excited_probability']:.7g}, success<={bound['max_success_equal_prior_from_gap']:.9g}",
              flush=True)
    return dict(target_modes=ma,pump_modes=mx,target_quanta_cap=da,pump_levels_per_mode=dx,
                steps=steps,dimension=len(e.energy),baseline=baseline,rows=rows)


def main():
    sweeps = []
    for ma,mx in [(1,1),(2,2),(4,2),(5,2),(8,2),(12,2),(16,4),(24,8),(40,16),(79,79)]:
        e = Experiment(ma,mx)
        values = {str(a):e.classical(a,650) for a in (-8,-2,2,8)}
        print("Classical mode control",ma,mx,"A=-8",values["-8"]["total"],
              "early",values["-8"]["early_change"],flush=True)
        sweeps.append(dict(target_modes=ma,pump_modes=mx,steps=650,values=values))
    q = [
        compare(1,1,8,14,700,[1.2,64,512]),
        compare(1,1,10,23,1000,[1024,2048]),
        compare(1,1,12,28,1300,[1024,2048]),
        compare(4,2,2,6,440,[-8,-2,2]),
        compare(4,2,4,5,440,[-2]),
        compare(4,2,4,5,880,[-2]),
        compare(5,2,2,6,440,[-2,-8]),
        compare(5,2,4,4,440,[-2,-8]),
        compare(8,2,2,5,440,[-2,-8]),
    ]
    result = dict(window_center=CENTER,window_halfwidth=WT,drive_end_bound=PULSE_END,
                  early_check_time=EARLY,sites=79,matched_classical_sweep=sweeps,quantum_comparisons=q,
                  observed_physical_arrival="NOT_TESTED: retained global modes violate spatial locality")
    Path(__file__).with_name("quantum-pump-results.json").write_text(
        json.dumps(result, indent=2, allow_nan=False)+"\n",encoding="utf-8",newline="\n")


if __name__ == "__main__":
    main()
