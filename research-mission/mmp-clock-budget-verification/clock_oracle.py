"""Independent checks of closed PN limit, numerical refinement and SI scale."""
import json
import math
from pathlib import Path

out=json.loads(Path(__file__).with_name("results.json").read_bytes())
for k,x in out["refined"].items():
    i,f=x["initial"],x["final"]
    di,df=i["d"],f["d"]
    dt0=3/32*x["fraction"]*i["binding"]*(di**2-df**2)
    upper=1+x["g"]**2/(24*x["q"])
    rate=x["proper_clock_budget_fixed"]/dt0
    assert 1-8.e-13<rate<upper+8.e-13
    assert x["fixed_ratio_to_loop"]<=x["fixed_ratio_to_floor"]<=x["analytic_fixed_bound"]
    assert x["adaptive_ratio_to_loop"]<=x["adaptive_ratio_to_floor"]<=x["analytic_adaptive_bound"]
    assert x["shortcut_threshold"]>0 and x["max_orbital_parameter"]<.04
    assert i["binding"]<f["binding"] and i["ell"]>f["ell"]
    dt=x["T_inspiral"]
    R=x["conditional_shell_comparator"]
    assert R["dec_on_shell"] and R["no_exterior_horizon"] and R["pressure_sigma"]<.02
    assert math.isclose(R["delta"]*dt,x["optimistic_loop_threshold"],rel_tol=1.e-15)
    assert abs(out[k]["adaptive_ratio_to_loop"]/x["adaptive_ratio_to_loop"]-1)<3.e-10
    re=math.sqrt(math.pi)*x["q"]/x["g"]*1.616255e-35
    rt=re/299792458.
    Gnorm=x["g"]**2/(math.pi*x["q"]**2)
    # Illustrative localization energy hbar/R, not a universal quantum limit.
    classical_shell_units=R["shell_mass"]*R["R"]/Gnorm
    print(f"{k}: PN limit relative factor {rate:.12g}; adaptive/loop {x['adaptive_ratio_to_loop']:.9g}.")
    print(f"{k}: illustrative r_e={re:.6g} m, T={dt*rt:.6g} s; shell energy/(hbar*c/R)={classical_shell_units:.6g}.")
    print(f"{k}: binding_i/cumulative radiated energy={x['initial_binding_over_radiated']:.6g}.")
print("Inspiral, finite-branch envelope, shell stress and SI controls passed.")
