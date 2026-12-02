"""Join distinct calculations only on identical seeds. Some independent scans have different grids."""
import json
import math
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'chronos/chronos_next_drive'))
from moving_rn_overlap import experiment

here=Path(__file__).resolve().parent
read=lambda n:json.loads((here/n).read_bytes())
direct=read("scalar-results.json")["cases"]
scalar=[]
for group,rows in direct.items():
    if group=="refinements":continue
    matched=group.startswith("phase_matched")
    for row in rows:
        t,a=row["theta"],row["alpha"]
        if a>t/8: continue  # outside the uniform comparison bound; oracle keeps these separately.
        q=experiment(a,t,1. if matched else 0.,0. if matched else 1.)
        lo,hi=q["swave_kick_per_epsilon"]
        v=row["half_core_budget_per_epsilon"]
        assert lo-5e-12<=v<=hi+5e-12,(q,v)
        scalar.append(dict(theta=t,alpha=a,group=group,bracket=[lo,hi],direct=v))
trace=read("trace-results.json")
joint=[]
for row in trace["rows"]:
    f=row["family"];a,t=row["alpha"],row["theta"]
    if a>t/8:continue
    q=experiment(a,t,float(f=="matched"),float(f=="extremal_minus_one"))
    eps=row["required_epsilon"]
    base=1/(150*math.pi)
    gam=-1/(math.pi/(2*a)-q["static_gap"])
    m=1+q["mass_minus_charge"]
    far_F=(2*m+5*gam)/(20*math.pi)
    far_f=-(6*m+5*gam)/(60*math.pi)
    assert abs(far_F+3*far_f+m/(5*math.pi))<1e-14
    # X=-int R Nr^2dy. This is a REQUIRED correction, not a computed dressed solution.
    goal_eps=(1/q["swave_kick_per_epsilon"][0] if q["swave_kick_per_epsilon"][0]>0 else None)
    record=dict(family=f,theta=t,alpha=a,trace_epsilon=eps,
                joint_swave_at_positive_epsilon=[eps*x for x in q["swave_kick_per_epsilon"]] if eps>0 else None,
                all_mode_upper_at_positive_epsilon=(eps*q["all_mode_kick_upper_per_epsilon"]
                     if eps>0 and "all_mode_kick_upper_per_epsilon" in q else None),
                extra_anomaly_over_extremal_RN=row["rhs_per_epsilon"]-base,
                dressed_subtracted_curvature_change_per_epsilon_for_unit_strip=(
                    row["rhs_per_epsilon"]-base-row["minus_integrated_R"]/goal_eps if goal_eps else None),
                unit_strip_design_epsilon=goal_eps,required_F3_per_epsilon=far_F,required_f3_per_epsilon=far_f)
    joint.append(record)
w=next(r for r in joint if r["theta"]==1/64 and r["alpha"]==(1/64)**4 and r["family"]=="extremal")
assert 0 < w["all_mode_upper_at_positive_epsilon"] < .006
print(f"{len(scalar)} direct scalar rows inside analytic brackets; {len(joint)} same-background trace/dispersion comparisons.")
(here/"joint-results.json").write_bytes((json.dumps(dict(dispersive_controls=scalar,trace_rows=joint),
                                            indent=2,allow_nan=False)+"\n").encode())
