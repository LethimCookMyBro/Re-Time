"""Exact partial-access checks for the 2007 Ori vacuum–dust data, not a global evolution."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from shell_front import bisect


def dust_bound():
    theta_c=math.acosh(2.)
    A=2*theta_c+1
    # Positive L and the exact dust inequality, not the conservative profile of Eq. (22).
    delta=bisect(lambda x:(A+x)*(math.cosh(x)-1)-A,.1,2.)
    alpha=A+delta
    assert A*math.sinh(delta)/(math.cosh(delta)-1)**2>1
    return {"theta_c":theta_c,"theta2_strict_lower_bound":A,
            "minimizer_of_relaxed_bound_delta":delta,"L0_over_3mu_strict_lower_bound":alpha,
            "period_over_4mu_strict_lower_bound":3*math.pi*math.sqrt(3)*alpha/2,
            "initial_compactness_2M_over_R1_strict_lower_bound":4*alpha**2/3}


def winding(log_offset, log_holonomy, turns):
    """log[(r−2mu)/(2mu)] after v increases by turns*period on p_v>0 branch."""
    if not (math.isfinite(log_offset) and log_offset<=1 and log_holonomy>0 and turns>=0):
        raise ValueError("need a finite near-horizon positive offset and future winding")
    if turns==0:
        return log_offset,0.
    target=log_offset+math.exp(log_offset)-log_holonomy*turns
    y=target
    for _ in range(20):
        e=math.exp(y)
        nxt=y-(y+e-target)/(1+e)
        if nxt==y:
            break
        y=nxt
    logf=lambda v:v-math.log1p(math.exp(v))
    return y,logf(log_offset)-logf(y)


def flat_dust_gap(gap_over_mu, radius1_over_mu):
    """Earliest regular outer-edge influence in the homogeneous contracting collar."""
    if not 0<gap_over_mu<radius1_over_mu:
        raise ValueError("must have a collar with positive initial inner radius")
    tcr=2*math.sqrt(3)
    z=gap_over_mu/(3*tcr)
    if z>=1:
        return {"state":"no_regular_crossing_in_homogeneous_reference_before_crunch"}
    a=(1-z)**2
    R=radius1_over_mu*a
    M=radius1_over_mu**3/54
    return {"state":"causal_boundary_reaches_R1_before_crunch_in_spherical_reference",
            "dust_proper_crossing_time_over_mu":tcr*z*(3-3*z+z*z),
            "r_areal_crossing_over_mu":R,"compactness_at_crossing":2*M/R,
            "max_outward_areal_speed_at_crossing":outgoing_rate(M,R,0.)}


def outgoing_rate(M,R,E):
    """Upper future radial areal speed in a regular contracting LTB sector with R_q>0."""
    if min(M,E)<0 or R<=0:
        raise ValueError("need positive areal radius and nonnegative M,E")
    return (1-2*M/R)/(math.sqrt(1+2*E)+math.sqrt(2*M/R+2*E))


def run():
    bounds=dust_bound()
    L=bounds["period_over_4mu_strict_lower_bound"]
    return {"scope":"Ori 2007 exact vacuum characteristic and regular spherical exterior screen; no nonspherical continuation",
            "strict_monotone_Ori_layer_limits":{**bounds,"affine_holonomy_gain_strict_lower_bound":math.exp(L)},
            "near_horizon_windings_at_infimum_not_a_construction":[
                {"turn":n,"log_r_offset_over_2mu":v[0],"log_local_frequency_gain":v[1]}
                for n in (0,1,2,10,30) for v in [winding(math.log(.1),L,n)]],
            "maximum_regular_flat_dust_comoving_travel_over_mu":6*math.sqrt(3),
            "there_is_no_global_escape_claim":True,
            "conditional_collar_tests_at_R1_equal_150mu":[{"initial_gap_over_mu":gap,**flat_dust_gap(gap,150.)}
                for gap in (2.,5.,10.,6*math.sqrt(3),11.)]}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    out=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(out,encoding="utf-8",newline="\n")
    print(out,end="")

